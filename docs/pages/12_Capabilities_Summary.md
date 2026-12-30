@page 12_Capabilities_Summary Capabilities Summary

@anchor _Capabilities_Summary

@pagemeta{Reference, All readers, Capability statuses enforced by make audit-capability}

This page summarizes current capabilities from YAML + `picurv` without editing C source.
It is organized by workflow stage rather than just a feature bullet list.

@tableofcontents

@section p12_ingest_sec 1. Input and Grid Capabilities

PICurv currently supports three grid ingestion modes:

- `programmatic_c`: C-side structured grid generation,
- `file`: external `.picgrid` read path with scaling/validation,
- `grid_gen`: pre-run Python generator orchestration.

`grid_gen` offers two composed geometries rather than a list of named shapes: `box`, a
Cartesian block whose bounding walls are piecewise height fields, and `sweep`, a
cross-section carried along a piecewise centreline. Both accept an ordered placement and
similarity transform list. Both are supported: every feature closes a uniform flow in the
solver's metrics, and a solve on a swept circle converges at second order. See
**@ref 48_Grid_Generator_Guide**.

Domain controls include:

- `models.physics.dimensionality: 2D`, which holds the i velocity component fixed on
  an unchanged 3-D grid,
- per-direction geometric periodicity for Eulerian fields, derived from paired
  BCs and requiring matching surfaces under a constant translation,
- MPI decomposition from `--ni/--nj/--nk`, `cluster.yml` `execution.decomposition`, or chosen from the grid and multigrid levels.

Closed, stationary bodies can stand in the grid (`immersed_bodies`, experimental): their STL
surfaces are placed with the same transforms, and the flow goes around or through them along the
cell faces next to the surface. Particles are refused in such a case. See @ref p07_bodies_sec.

@section p12_physics_sec 2. Physics and Model Selection

Supported high-level operation modes:

- solve from numerically evolved Eulerian fields,
- load/restart from prior field outputs,
- analytical Eulerian fields, prescribed from any source on a programmatic or file grid.

Particle controls include:

- particle count,
- initialization modes (`Surface`, `Volume`, `PointSource`),
- restart modes (`init`, `load`),
- grid-to-particle interpolation method (`Trilinear` direct cell-center, `CornerAveraged` legacy, or `FaceFlux` divergence-free velocity from face fluxes),
- scalar micromixing update path (IEM-style `Psi` model),
- per-face particle boundary policy (`reflect` at walls, `remove` at inlets and outlets, `wrap` on periodic faces).

A particle crossing a periodic face re-enters through the paired face, shifted by the seam translation (`particle_policy: wrap`).

@subsection p12_turbulence_ssec 2.1 Turbulence Models

Four LES closures are selectable. `constant_smagorinsky` applies a prescribed
coefficient and allocates no coefficient field. `dynamic_smagorinsky` measures the
coefficient each update through the Germano identity and Lilly's least-squares
contraction, with selectable grid filter width, test-filter kernel and width ratio,
coefficient averaging set, and limiting policy. `vreman` and `wale` need no coefficient
field, test filter or averaging and vanish in pure shear; `vreman` resolves each grid
direction by the cell's own spacing. Entries and full detail at
@ref p07_les_sec; the formulation is derived in @ref 72_LES_Turbulence_Closure.

@note All four models are **supported**. On the AGARD HOM02 benchmark, started from a
DNS field, every one removes the energy pile-up an unmodelled run builds at the grid
cutoff, and the dynamic coefficient settles at 0.18-0.19; none keeps the resolved energy
decay within 10% of the DNS during start-up (@ref p72_status_sec). The dynamic model with
homogeneous averaging reproduced Lee & Moser's Re_tau = 1000 channel within criteria fixed
beforehand, with a Werner wall model in the formulation it had then. The `geometric_mean` width is supported on
orthogonal cells, where it reproduces `cube_root_volume`. The `simpson_ik` test filter is
supported for planes homogeneous in xi and zeta, after a fix to its dynamic-procedure weighting.

There is no RANS closure. A `k_omega` selector existed until 2026-09-22, but nothing
behind it was ever implemented, so it was removed and the subsystem returned to planned;
`models.physics.turbulence.rans` is now refused at validation (@ref p57_rans_sec). Wall
functions are configured separately from the LES closure, and offer three
laws - `log_law`, `werner`, and `cabot`. Each is a stress boundary condition: the law's
`u_tau^2`, evaluated from the resolved velocity of the second cell from the wall, is
applied on each wall face, and the resolved velocity is left as it is. `log_law` is supported: in the wall-modelled channel at Re_tau = 1000 it meets every
criterion fixed beforehand against Lee & Moser. `werner` is experimental: in the same
channel its friction velocity is 3.4% high, outside the 3% criterion.
`cabot` is known-defective: on the same channel its pressure-gradient term put the friction
velocity 22% low.

@note A wall model is not independent of the turbulence model in the way its
configuration placement suggests. It supplies the stress of a layer the mesh does not
resolve, which is only meaningful if the unresolved motions are modelled somewhere, so
a wall model with LES disabled is rejected - there is no implicit-LES scheme here to
stand in - and a wall model on a laminar case is rejected outright. Whether the first
cell falls in the selected law's valid range depends on the mesh and is checked at
runtime instead.

@section p12_solver_sec 3. Numerical Solver Stack

Momentum:

- named momentum strategy selection,
- active implementations: `Explicit RK4`, `Dual Time Picard Jameson RK`, and
  `Newton Krylov` (see @ref p08_entries_sec for the comparison and status of each),
- tunable tolerances and pseudo-CFL controls (Picard-Jameson only).

@note `Explicit RK4` and `Dual Time Picard Jameson RK` are `supported`, with measured
orders at @ref p08_entries_sec. `Newton Krylov` is `supported` within its documented
scope, with a 144-rank channel campaign using no preconditioner; its quantitative DNS
discrepancy is recorded at @ref p55_channel_evidence_sub. The frozen-Jacobian
preconditioner is `supported` on a three-grid laminar curved-duct campaign
(@ref p55_bend_evidence_sub), with no performance claim. `Dual Time Picard Jameson RK` is the production default.

Pressure:

- multigrid Poisson workflow with an `fgmres` or `cg` outer method,
- level/sweep/semi-coarsening controls,
- PETSc passthrough flags for advanced tuning.

See method details in **@ref 21_Methods_Overview**.

@section p12_bc_sec 4. Boundary and Runtime Controls

Boundary capabilities include validated type-handler pairings across inlet/outlet/wall/periodic classes. Walls take
`noslip`, `moving` along themselves, or `free_slip`, which is also how a plane of symmetry is modelled:
a channel half bounded by a free-slip wall reproduces the full channel's half to round-off,
laminar, LES and Newton Krylov alike.
Runtime controls include:

- fixed run-owned output, restart-input, log, and analysis homes,
- function-level logging allowlists,
- profiling critical function lists,
- monitor verbosity and cadence controls,
- online field-statistics windows accumulated during the solve, checkpointed with
  the flow state and resumed on continuation.

@section p12_post_sec 5. Post-Processing and Statistics

Pipeline capabilities include:

- Eulerian transforms (dimensionalization, nodal averaging, Q-criterion, normalization),
- Lagrangian particle tasks,
- particle statistics reduction pipeline (currently MSD family),
- derived Eulerian field statistics: Reynolds stresses, RMS, turbulent kinetic
  energy, turbulent fluxes, and the per-point variance (`point_variance`) from windows
  the solver accumulated online,
- single-instant ensembles defined in the post recipe: the moments of
  the particles within each cell, or of a snapshot field, derived the same way,
- profiles of any of those statistics merged over homogeneous directions,
- conductor-side reducers over those profiles: a channel's wall-unit profile and
  per-step thickness histories, and a duct's cross-section and bisectors,
- output field selection from checkpoint payloads (input extensions are fixed to `dat`),
- optional physical-time PVD collections spanning compatible restart ancestry,
  controlled by `post.yml -> io.paraview_series`; see @ref p66_pvd_evidence for
  the direct tests and unverified scenarios.

@section p12_orchestration_sec 6. Cluster and Study Orchestration

Single-run cluster flow (`run --cluster ...`):

- scheduler script generation,
- optional submission,
- solver/post dependency chaining,
- run manifests.

Study flow (`sweep`):

- parameter matrix expansion,
- array script generation,
- metric aggregation and optional plots,
- study manifest and reproducible directory structure.

@section p12_lifecycle_sec 7. Workspace, Assets, and Data Lifecycle

`picurv init` creates a workspace whose editable configuration, imported inputs,
reusable assets, runs, and studies each have a fixed home. Run-owned directory names
are part of that contract rather than a monitor setting; the topology and the guards
that hold it are in @ref p71_topology_sec.

External files enter a workspace explicitly. `picurv inputs import <kind> <source>`
records a checksum and an ownership mode, and `reference` mode registers a path
without copying it, so an unavailable external target fails loudly instead of
silently. Entries at @ref p05_cap_input_mode_sec.

`picurv precompute` resolves the grid, initial-condition, inlet-profile, and immersed-surface provider
graph and publishes each result as an immutable content-addressed object in the
workspace asset store. Identity covers the normalized provider settings, the checksums
of referenced files, and the PICurv build, so an unchanged input reuses its object and
any change selects a new one. Runs materialize what they need by reflink, hardlink, or
copy and record the mapping. `--require-precomputed` refuses to build a missing object
instead of quietly rebuilding it; `--fetch-missing` looks in configured storage first.
A provider that only exists inside the simulator is reported rather than imitated.

Branching a run with `--restart-from` carries the checkpoint's physical fields but
starts field-statistics accumulators empty unless `--statistics-state carry` asks for
the saved window state. Entries at @ref p52_cap_restart_stats_sec.

`picurv storage` moves finished runs, studies, and study members through an `rclone`
remote. `protect` uploads and verifies while keeping every local file; `offload` does
the same and then prunes the verified payload according to an offload policy that
chooses what stays local, with `--retain`/`--drop` adjusting that preset one component
at a time. Compression policy entries are at @ref p61_cap_comp_sec, offload policy
entries at @ref p61_cap_policy_sec, and retention component entries at
@ref p61_cap_retain_sec. Cold data is marked, so continuation,
post-processing, submission, and study reaggregation refuse it with the restore command
rather than mistaking pruned output for output that was never produced.

`picurv version`, `picurv versions`, and `picurv source` report and select the release
and build identity that runs, checkpoints, and archives are stamped with.
`picurv version status` additionally validates that the conductor, both executables, and
any workspace version requirement agree, and exits non-zero when they do not.

@section p12_inspection_sec 8. Run Inspection and Plotting

`picurv summarize` supports:

- curated run, case, solver, and monitor configuration dashboards,
- selected-step health summaries from continuity, particles, momentum, Poisson, profiling, memory, and convergence logs,
- discovery of available plottable numeric histories with `--list-plot-series`,
- full or last-N append-order time-history plots with `--plot` and `--last`,
- per-block and per-function lines, automatic positive residual/norm log scaling, explicit saves, and headless fallback.

PICurv owns run/log interpretation; standalone `generators/plot.gen` renders
versioned normalized JSON requests without knowing run-directory layouts.

@section p12_extension_sec 9. Extensibility Status

Current extension pathways are documented and active for:

- YAML contract extension,
- ingestion mapping updates,
- workflow orchestration growth,
- method-level and model-level solver extension.

Reference pages:

- **@ref 14_Config_Contract**
- **@ref 15_Config_Ingestion_Map**
- **@ref 16_Config_Extension_Playbook**

@section p12_next_steps_sec 10. Suggested Reading Order

1. **@ref 13_Code_Architecture**
2. **@ref 21_Methods_Overview**
3. **@ref 31_Momentum_Solvers**
4. **@ref 34_Particle_Model_Overview**

@page 07_Case_Reference Configuration Reference: Case YAML

@anchor _Case_Reference

For the full commented template, see:

@verbinclude master_template/master_case.yml

`case.yml` defines physical setup, grid source, domain topology, and boundary conditions.
It is intentionally modular: the same `case.yml` can be paired with different `solver.yml`, `monitor.yml`, and `post.yml` profiles when the combination remains contract-compatible.

@tableofcontents

@section p07_properties_sec 1. properties

```yaml
properties:
  scaling:
    length_ref: 0.1
    velocity_ref: 1.5
  fluid:
    density: 1000.0
    viscosity: 0.001
  initial_conditions:
    source: {components: cartesian, expression: {u: 1.5}}
```

Alternative IC forms:

```yaml
# Speed along the grid lines
initial_conditions:
  source: {components: curvilinear, expression: {u_zeta: 1.5}}
  constraints: {project: true}    # for a curved grid

# A generated field, staged as it is written
initial_conditions:
  source:
    generator: spectral_velocity
    params: {seed: 12345, spectrum: {type: k4_exponential, k0: 4.0, k_cut: 20.0}}

# File-backed Cartesian velocity
initial_conditions:
  source: {type: file, field: Ucat, path: initial_conditions/velocity.dat}
```

Key mappings:
- `scaling.length_ref` -> `-scaling_L_ref`
- `scaling.velocity_ref` -> `-scaling_U_ref`
- `fluid.density` and `fluid.viscosity` are used by `picurv` to compute Reynolds number -> `-ren`
- `source` -> quoted `-ic_source_*` options
- a file or generator term (`ic_gen`, `spectral_velocity`, `resampled_velocity`,
  `stability_mode_velocity`) -> `-ic_field` and staged `-ic_dir`

For the scaling model and conversion logic, see **@subpage 19_Nondimensionalization**.
For detailed startup behavior of initial conditions, see **@ref 33_Initial_Conditions**.

Practical contract notes:

- `initial_conditions` is a `source`: expressions, a generator, a file, or a `sum` of expressions
  and at most one of those (@ref p33_source), optionally with
  `constraints: {scale, bulk_velocity, project}`.
- `generator: ic_gen` runs your own `params.script`.
- channel/duct spectral providers require no-slip wall pairs, periodic remaining axes,
  and explicit initial plane/line spectra; see @ref p33_wall_spectral_sec.
- file-backed ICs accept one PETSc binary `Ucat` or `Ucont` vector and currently require a single-block case.
- `eulerian_field_source` and restart selection supersede `initial_conditions`.

@section p07_run_control_sec 2. run_control

```yaml
run_control:
  dt_physical: 0.0001
  start_step: 0
  total_steps: 2000
```

Mappings:
- `dt_physical` -> `-dt` (non-dimensionalized)
- `start_step` -> `-start_step`
- `total_steps` -> `-totalsteps`

Restart is handled via CLI flags rather than `case.yml` keys:
- `--restart-from <previous_run_dir>` -> `picurv` resolves the prior run's actual restart source directory and emits `-restart_dir <absolute_previous_source>`
- `--continue` -> shorthand for resuming from the most recent run of the same case

@section p07_grid_sec 3. grid

Supported modes:
- `programmatic_c`
- `file`
- `grid_gen`

Mode compatibility note:

- for normal `solve` and `load` workflows, all three grid modes are supported.
- for `solver.yml -> operation_mode.eulerian_field_source: analytical`, `grid.mode` is `programmatic_c` or `file`.

The MPI decomposition is not a case property: it is given with `--ni/--nj/--nk`, by
`cluster.yml -> execution.decomposition`, or chosen from the grid
(@ref p05_decomposition_ssec). `grid.da_processors_x/y/z` (and the older
`grid.programmatic_settings.da_processors_*`) are deprecated: they are still read, with a
warning, below the other two sources.

@subsection p07_grid_prog_ssec 3.1 mode: programmatic_c

`programmatic_settings` supports per-block lists for geometry arrays:
- `im/jm/km`
- `xMins/xMaxs`, `yMins/yMaxs`, `zMins/zMaxs`
- `rxs/rys/rzs`
- `cgrids` — per-block integer, forwarded to `-cgrids`, default `0`. It does not change the
  geometry `programmatic_c` builds: `src/grid.c` always produces a stretched Cartesian block
  regardless of its value. The only consumer is `Metric.c`'s periodic ghost reconstruction,
  where `cgrids: 1` swaps a translational seam correction for a coincident-node one
  appropriate to a true wrap-around (O-grid/annulus) topology. Setting it to `1` on the
  Cartesian geometry this mode actually builds corrupts the metric at a periodic seam rather
  than enabling curvilinear geometry; leave it at `0`.

Dimension contract:
- `im/jm/km` in YAML are cell counts.
- `picurv` converts them to node counts before emitting `-im/-jm/-km` for the C runtime.
- `xMins/xMaxs/yMins/yMaxs/zMins/zMaxs` are physical units, exactly like a `file`-mode
  `.picgrid`. The C runtime divides each bound by `properties.scaling.length_ref`
  immediately after parsing them, so the domain the solver evolves is non-dimensional
  regardless of which `grid.mode` produced it. See @ref p19_fields_sec.

Important constraint:
- `grid.da_processors_x/y/z` are deprecated (@ref p05_decomposition_ssec); per-block processor decomposition is not implemented.

@subsection p07_grid_file_ssec 3.2 mode: file

```yaml
grid:
  mode: file
  source_file: my_grid.picgrid
```

`picurv` validates existence and prepares normalized grid data for C-side ingestion.
`grid.legacy_conversion` was removed; a `.picgrid` staged this way must already be in
canonical format.

@subsection p07_grid_gen_ssec 3.3 mode: grid_gen

```yaml
grid:
  mode: grid_gen
  generator:
    config_file: config/grids/coarse_square_tube_curved.cfg
    grid_type: sweep
    cli_args: ["--ncells-i", "96", "--ncells-j", "96"]
```

This runs `generators/grid.gen` before solver launch and stages generated grid artifacts into the run config.
`grid.generator.config_file` is required today; `picurv` does not synthesize a temporary grid config.
`grid.gen` accepts cell-count inputs (`ncells_*` / `--ncells-*`) and writes node counts into the generated `.picgrid` header.

For direct `grid.gen` usage, generator types, and config-file structure, see **@ref 48_Grid_Generator_Guide**.

@section p07_cap_gridmode_sec 3.4 Grid Ingestion Mode Entries

@htmlinclude generated/capability_inventory_grid_mode.html

@subsection p07_cap_gridmode_file_sub file

@anchor p07_cap_gridmode_file

**Identity.** `grid.mode: file` with `grid.source_file` naming a `.picgrid` file.

**What it does.** Reads an externally produced curvilinear mesh. `picurv` validates that the file exists and stages it as `<run.inputs>/grid/grid.run`, so the run carries the mesh it was computed with rather than a path that may later change.

**When to choose it.** When the geometry came from `grid.gen`, from a mesher, or from a previous study, and you want the exact same mesh across runs. Prefer it over `grid_gen` once a mesh is settled: regenerating on every launch is a way to silently change geometry.

**Parameters it owns.** `grid.source_file` -> the staged `.picgrid` path.

**Interactions.** Mutually exclusive with `programmatic_c` and `grid_gen`. Compatible with an analytical field.

**Diagnostics.** The startup banner reports the resolved grid source. A missing or unreadable file is a fatal `picurv validate` error naming the path, not a runtime failure.

**Evidence.** Production exercised - `examples/search_robustness` runs from a staged `.picgrid`. It carries the only grid file the examples still ship: `bent_channel` moved to `grid_gen` once the generator could express its geometry, which removed a duplicate of the same 2.9 MB file. Analytically verified - `curvilinear-gcl-2026-09-18`: the face-area metrics of a curvilinear file grid close to round-off in every cell; `eulerian-source-domain-modes-2026-09-21`: a curvilinear pipe loaded as a file reproduced the grid, velocity and pressure of the same run from `grid_gen` exactly after ten steps; `grid-generator-closure-2026-09-21`: every generator feature, loaded as a file grid, closes a uniform flow to round-off.

**Limitations.** `picurv` does not inspect the mesh beyond existence and header validity, so a geometrically wrong but well-formed file is accepted here and only shows up in metric or Jacobian diagnostics. The solver itself refuses a uniformly left-handed file, whose logical axes would need renumbering (@ref p48_cap_xform_reverse).

@subsection p07_cap_gridmode_programmatic_c_sub programmatic_c

@anchor p07_cap_gridmode_programmatic_c

**Identity.** `grid.mode: programmatic_c` with a `grid.programmatic_settings` block.

**What it does.** Builds a structured block directly in the C runtime from cell counts, extents, and stretching ratios. No mesh file exists or is read.

**When to choose it.** For Cartesian boxes - channels, ducts, isotropic boxes - and for anything where the geometry is a handful of numbers you want in the case file rather than in a binary alongside it.

**Parameters it owns.** `grid.programmatic_settings.im/jm/km` (cell counts, converted to node counts before `-im/-jm/-km`), `xMins/xMaxs`, `yMins/yMaxs`, `zMins/zMaxs`, `rxs/rys/rzs`, and `cgrids` -> `-cgrids` - see @ref p07_grid_prog_ssec for why this is not a real geometry choice.

**Interactions.** Mutually exclusive with `file` and `grid_gen`. Compatible with an analytical field. Per-block lists are supported for the geometry arrays, but the MPI decomposition stays global: per-block processor decomposition is not implemented.

**Diagnostics.** The startup banner reports the resolved block extents and counts. A count/extent mismatch across per-block lists is a validation error naming the offending key.

**Evidence.** Production exercised - `examples/flat_channel`; integration verified - `make unit-grid`. Analytically verified - `duct-inlet-handlers-2026-09-21`: a programmatic square duct develops to the Poiseuille series at second order; `poisson-options-2026-09-21` and `initial-conditions-2026-09-21` run on it.

**Limitations.** Restricted to a rectangular Cartesian block - `cgrids` does not add curvilinear geometry (@ref p07_grid_prog_ssec). Anything bent, branched, or externally meshed needs `file` or `grid_gen`.

@subsection p07_cap_gridmode_grid_gen_sub grid_gen

@anchor p07_cap_gridmode_grid_gen

**Identity.** `grid.mode: grid_gen` with a `grid.generator` block naming a config file and a `grid_type`.

**What it does.** Runs `generators/grid.gen` before the solver launches and stages the generated `.picgrid` as `<run.inputs>/grid/grid.run`. The generated mesh, not the generator invocation, is what the solver reads.

**When to choose it.** While a geometry is still being iterated - sweeping cell counts or bend angles across a study, where regenerating per case is the point. Once the mesh is settled, switch to `file` so the geometry stops depending on the generator's behaviour.

**Parameters it owns.** `grid.generator.config_file` (required; `picurv` does not synthesize one), `grid.generator.grid_type` -> **@ref p48_cap_geom_sec**, and `grid.generator.cli_args` for per-run overrides such as `--ncells-i`.

**Interactions.** Mutually exclusive with `file` and `programmatic_c`. Compatible with an analytical field. The generator accepts cell counts (`ncells_*`) and writes node counts into the `.picgrid` header, so the count convention matches `programmatic_c` at the YAML boundary.

**Diagnostics.** Generator stdout is captured into the run's scheduler log, and the staged grid appears as `<run.inputs>/grid/grid.run`. A generator failure aborts before the solver launches.

**Evidence.** Production exercised - `examples/periodic_test` cases stage grids this way. Analytically verified - `duct-poiseuille-picard-2026-09-18` on a generated box and `pipe-poiseuille-curvilinear-2026-09-18` on a generated swept circle, each at second order.

**Limitations.** Adds a build step to every launch, and the run's geometry depends on the generator's current behaviour rather than on a fixed artefact. `config_file` is mandatory today.

@section p07_models_sec 4. models

```yaml
models:
  physics:
    dimensionality: "3D"
    turbulence:
      les:
        enabled: false
      wall_function:
        enabled: false
    particles:
      count: 0
      init_mode: "Surface"
      restart_mode: "init"
```

Common mappings:
- periodic axes are derived from paired `PERIODIC` boundary conditions before
  DMDA creation; `models.domain` does not accept periodic flags
- `physics.dimensionality: "2D"` -> `-TwoD 1`
- `physics.turbulence.les.enabled/model` -> `-les` (`0` none, `1` constant Smagorinsky, `2` dynamic Smagorinsky, `3` Vreman, `4` WALE)
- `physics.turbulence.les.constant_cs` -> `-les_constant_cs`
- `physics.turbulence.les.vreman_coefficient` -> `-les_vreman_coefficient`
- `physics.turbulence.les.wale_coefficient` -> `-les_wale_coefficient`
- `physics.turbulence.les.dynamic_frequency` -> `-les_dynamic_frequency`
- `physics.turbulence.les.filter_width` -> `-les_filter_width`
- `physics.turbulence.les.test_filter.kernel/width_ratio` -> `-les_test_filter_kernel`, `-les_test_filter_width_ratio`
- `physics.turbulence.les.averaging.mode/directions` -> `-les_averaging_mode`, `-les_averaging_directions`
- `physics.turbulence.les.clipping.mode/max_cs/min_viscosity_ratio` -> `-les_clip_mode`, `-les_clip_max_cs`, `-les_min_viscosity_ratio`
- `physics.turbulence.les.gradient_model.enabled` -> `-les_gradient_model`
- the coefficient log is set in `monitor.yml -> diagnostics.les` (@ref p09_les_diagnostics_sub); `physics.turbulence.les.diagnostics` is its deprecated former location, still read with a warning
- `physics.turbulence.wall_function.enabled/model` -> `-wallfunction` (`1` log law, `2` Werner-Wengle, `3` Cabot)
- `physics.turbulence.wall_function.roughness_height` -> `-wall_roughness` (`log_law` only); a physical length, divided by `length_ref`
- `physics.particles.particles_per_cell` -> `-numParticles`, resolved from the grid (`Volume`: per cell; `Surface`: per face cell of the first `INLET` face); `physics.particles.count` -> `-numParticles` for `PointSource` only (@ref p45_contract_sec)
- `physics.particles.init_mode` -> `-pinit` (`Surface`, `Volume`, `PointSource`)
- `physics.particles.restart_mode` -> `-particle_restart_mode`
- `physics.particles.random_seed` -> `-particle_random_seed` (integer `0`..`2147483647`, default `12345`)
- `physics.particles.fields` -> `-particle_fields_*` (optional initial values of
  particle-carried fields, today `Psi`: a number, an expression, or regions over a
  background; see @ref p45_particle_values_sec)
- point source coordinates -> `-psrc_x/-psrc_y/-psrc_z`; a physical position, divided by `length_ref`

Legacy turbulence shorthand remains valid:

- `les: false` -> `-les 0`
- `les: true` or `les: 1` -> constant Smagorinsky (`-les 1`)
- `les: 2` -> dynamic Smagorinsky (`-les 2`)

`wall_function` is a sibling of `les` because a wall model is configured independently of
the closure it pairs with; the pairing rules are listed with the wall laws in
@ref p07_wall_laws_sec. There is no RANS closure: `models.physics.turbulence.rans` is
refused at validation, and the charter for a future one is at @ref p57_rans_sec.

Restart note:

- if `run_control.start_step > 0`, particles are enabled, and `restart_mode` is omitted, `picurv` warns that C will default to `load`.

For mode-specific particle behavior and restart flow, see **@ref 45_Particle_Initialization_and_Restart**.

@subsection p07_dim_sec 4.1 Dimensionality Entries

@htmlinclude generated/capability_inventory_domain_dimensionality.html

`models.physics.dimensionality` must be exactly `3D` or `2D`; any other spelling is
refused at validation.

@subsection p07_cap_dim_3d_sub 3D

@anchor p07_cap_dim_3d

**Identity.** `models.physics.dimensionality: "3D"`, the default. No `-TwoD` flag is
emitted, so the runtime value stays 0.

**What it does.** Evolves all three contravariant velocity components.

**When to choose it.** Every case that is not deliberately planar.

**Parameters it owns.** None.

**Interactions.** Required by generated initial conditions that build a fresh
three-dimensional field, such as `spectral_velocity`.

**Diagnostics.** None of its own: the generated control file carries no `-TwoD` line.

**Evidence.** Production exercised - every shipped example, including
`examples/flat_channel`, runs in 3D. Analytically verified - every solve measurement,
for instance `tgv2d-picard-order-2026-09-18`, runs in 3D.

**Limitations.** None of its own.

@subsection p07_cap_dim_2d_sub 2D

@anchor p07_cap_dim_2d

**Identity.** `models.physics.dimensionality: "2D"` -> `-TwoD 1`.

**What it does.** Zeroes the i-direction row of the momentum right-hand side in every
cell, so the i contravariant velocity component never moves from its initial value.
Nothing else changes: the grid, the pressure solve, and the particles stay
three-dimensional. It is a 3D solve with one momentum component held fixed, not a
two-dimensional discretization.

**When to choose it.** A flow that is planar in the j-k plane, on a grid thin in i, with
the i velocity component initialized to zero.

**Parameters it owns.** None.

**Interactions.** Supported by both momentum solvers: Newton Krylov holds the i component
through the time-derivative-only row the shared residual leaves (@ref p55_scope_sec).
Refused by generated initial conditions that need a fresh 3D field. Only the i direction can be held fixed from YAML; the runtime
also accepts `-TwoD 2` (j) and `-TwoD 3` (k), reachable only through a PETSc passthrough.

**Diagnostics.** The generated control file carries `-TwoD 1`; there is no startup banner
line for it.

**Evidence.** Unit verified - the active-row mask cases in
`tests/c/test_solver_kernels.c`, run by `make unit-solver`. Analytically verified -
`eulerian-source-domain-modes-2026-09-21`: a Taylor-Green vortex in the j-k plane with a
frozen i velocity ran 20 steps in 2D and in 3D; the i component moved by at most 3.1e-16
and the j and k components matched the 3D run to 2.8e-15. `tml-spectral-reference-2026-11-10`: a
2D tanh mixing layer at Re 500 converges to an independent spectral DNS from the same initial
field through roll-up and pairing, its growth-rate and momentum-thickness errors falling 3.4 to
4.2 times per halving of the grid. Integration verified -
`make smoke` (TwoD under Newton Krylov): on a planar channel periodic in i, Newton Krylov
and Picard agree to solver tolerance, laminar and constant-Smagorinsky LES, and the i
component stays at the pressure-solve tolerance.

**Limitations.** Nothing checks that the i component starts at zero. The pressure
projection still acts on every face, so the i component stays frozen only while the
pressure field does not vary along i; a flow that develops an i pressure gradient breaks
the planar assumption without warning.

@subsection p07_scalar_transport_sec Scalar transport parameters

Three parameters set how a particle-carried scalar diffuses and mixes. Each sits with the
part of the physics it belongs to:

```yaml
properties:
  fluid:
    schmidt_number: 1.0              # molecular: the scalar diffusivity is nu / Sc
models:
  physics:
    turbulence:
      turbulent_schmidt_number: 0.7  # subgrid: the scalar diffusivity is nu_t / Sc_t
    particles:
      iem_constant: 2.0              # C_IEM in the IEM mixing rate
```

Mappings:
- `properties.fluid.schmidt_number` -> `-schmidt_number`
- `models.physics.turbulence.turbulent_schmidt_number` -> `-turb_schmidt_number`
- `models.physics.particles.iem_constant` -> `-iem_constant`, the constant `C_IEM` in the IEM
  mixing rate `Omega = C_IEM Gamma_eff / Delta^2` (@ref p28_iem_sec)

Rules:
- the Schmidt numbers must be positive; `iem_constant` must be non-negative, and both
  configuration validation and the runtime require it to be finite
- the particles' Brownian motion has diffusivity `nu/Sc + nu_t/Sc_t`; a very large
  `schmidt_number` (`1.0e12`) without a subgrid model turns it off, which the uniform-flow
  advection examples use
- `iem_constant: 0` switches micromixing off: the particle update is skipped, so each
  particle's `Psi` is carried unchanged and bit-identical - a passive label
- omitted values use the C runtime defaults: `schmidt_number = 1.0`,
  `turbulent_schmidt_number = 0.7`, and `iem_constant = 2.0`
- `iem_constant` changes nothing while every particle's `Psi` is equal within each cell;
  `models.physics.particles.fields` gives `Psi` its initial values (@ref p45_particle_values_sec),
  and the verification scalar source, which also sets `Psi`, bypasses IEM; see @ref p28_iem_sec
- `solver.yml` `scalar_transport` is their deprecated former location, still read with a
  warning (@ref p08_scalar_transport_sec); a parameter set in both files is refused

@section p07_les_sec 5. LES Subgrid Models

The subgrid model is chosen by `models.physics.turbulence.les.model`.

@htmlinclude generated/capability_inventory_turbulence_les_model.html

@subsection p07_cap_les_none_sub none

@anchor p07_cap_les_none

**Identity.** `les.enabled: false`, or `model: none` -> `-les 0` ->
`NO_LES_MODEL`. Accepted spellings: `off`, `disabled`, `no_les`. The legacy
shorthand `les: false` is equivalent.

**What it does.** Disables subgrid modelling entirely. The momentum equations are
solved with molecular viscosity alone.

**When to choose it.** Laminar cases, and any DNS where the grid resolves the
dissipative scales. Also the correct choice while verifying something else: a
subgrid model is one more thing to be wrong when you are chasing a discrepancy.

**Parameters it owns.** None. Setting `constant_cs` or dynamic-model controls
alongside `none` has no effect.

**Interactions.** Wall
functions are configured separately and are not implied by disabling LES.

**Diagnostics.** The startup banner reports the resolved turbulence model. With no
model active, no eddy-viscosity field is computed or logged.

**Evidence.** Production exercised - `examples/flat_channel` and
`examples/bent_channel` both run with no subgrid model.

**Limitations.** None; this is the absence of a model rather than a model.

@subsection p07_cap_les_constant_smagorinsky_sub constant_smagorinsky

@anchor p07_cap_les_constant_smagorinsky

**Identity.** `model: constant_smagorinsky` -> `-les 1` -> `CONSTANT_SMAGORINSKY`.
Accepted spellings: `constant`, `smagorinsky`. The legacy shorthand `les: true` and
`les: 1` both select this model.

**What it does.** Applies a Smagorinsky eddy viscosity built from a **fixed**
coefficient and the local strain-rate magnitude, added to the molecular viscosity:
`nu_t = Cs^2 Delta^2 |S|`.

**When to choose it.** When you want subgrid dissipation, know a coefficient
appropriate to your flow, and would rather not pay for the dynamic procedure. It is
also the right choice on a geometry with no homogeneous direction, where a local
dynamic coefficient is at its noisiest.

**Parameters it owns.** `constant_cs` -> `-les_constant_cs`, the fixed coefficient, and
`filter_width` -> `-les_filter_width`, which sets how `Delta` is derived per cell.

@warning `constant_cs` defaults to **0.03**, which is a wall-bounded value. Isotropic
turbulence conventionally uses Lilly's 0.16-0.17, but only where the grid cutoff sits
in an inertial range; at low `Re_lambda` a smaller value near 0.1 is more appropriate.
The default is not a universal choice - set it deliberately for your flow.

**Interactions.** `dynamic_frequency` and the test-filter,
averaging, and clipping controls belong to the dynamic procedure, and the other models'
coefficients to those models; all are rejected here rather than silently ignored.

**Storage.** This model allocates no coefficient field. The coefficient is a number
from the configuration, so `nu_t` is built from it directly; nothing is synchronized,
checkpointed, or written to disk on its behalf.

**Diagnostics.** The startup banner reports the resolved turbulence model. With
the LES diagnostics enabled (`monitor.yml -> diagnostics.les`), `<run.analysis.metrics>/les_coefficient.csv` records the eddy-viscosity levels
and the modelled subgrid energy each step. The eddy-viscosity field is available for
output.

**Evidence.** Implemented, with unit coverage: `tests/c/test_les.c` case
`constant-model-needs-no-coefficient-field` runs the model with no coefficient field
allocated and checks the resulting `nu_t` against the closed form. Benchmark characterized - `hom02-les-execution-2026-10-09`: on AGARD HOM02 decaying isotropic turbulence started from Wray's 512^3 DNS field, the model at `constant_cs: 0.17` ran to the last DNS spectrum at 64^3, 32^3 and 64 x 64 x 32, and at 64^3 brought the cutoff-band energy from the unmodelled pile-up (mean log10 error +0.72 against the DNS) to +0.11.

**Limitations.** The coefficient is constant in space and time, so it cannot adapt near
walls and does not vanish in laminar regions the way a dynamic procedure does. On HOM02 at 64^3 (`hom02-les-accuracy-2026-10-09`, not met) the resolved energy runs up to 26% above the DNS during the first 1.5 time units and ends 14% below it; the low-band spectrum is within 0.093 RMS in log10.

@subsection p07_cap_les_dynamic_smagorinsky_sub dynamic_smagorinsky

@anchor p07_cap_les_dynamic_smagorinsky

**Identity.** `model: dynamic_smagorinsky` -> `-les 2` -> `DYNAMIC_SMAGORINSKY`.
Accepted spelling: `dynamic`. The legacy shorthand `les: 2` selects it.

**What it does.** Measures the model coefficient from the resolved field each update
rather than prescribing it, using the Germano identity and Lilly's least-squares
contraction. The resolved velocity is filtered a second time at a wider test scale; the
stress carried between the two scales is computable, and matching the model against it
determines the coefficient. The full derivation is in
**@ref 72_LES_Turbulence_Closure**.

**When to choose it.** When the coefficient should respond to the flow: transitional
regions, near walls, or decaying turbulence, where a single constant is wrong somewhere
in the domain.

**Parameters it owns.** `dynamic_frequency` -> `-les_dynamic_frequency`, plus the
`filter_width`, `test_filter`, `averaging`, and `clipping` blocks documented below.

**Interactions.** `constant_cs`, `vreman_coefficient`, and
`wale_coefficient` belong to the other models and are rejected here.

**Storage.** The coefficient field is stored in `CS` and checkpointed. It holds `C`, the
factor multiplying `Delta^2 |S|`, which is `Cs^2` in the classical notation - not `Cs`.
Under `clipping.mode: none` it is signed, because a negative coefficient is backscatter.

**Diagnostics.** With `monitor.yml -> diagnostics.les.enabled`, `<run.analysis.metrics>/les_coefficient.csv` records the
effective coefficient converted to `Cs`, its spatial spread, eddy-viscosity levels, and
the fractions of the domain that were backscattering or limited before clipping. Those
last two describe a pre-clipping state that no stored field preserves.
`diagnostics.les.cadence` sets the interval, and `diagnostics.les.yoshizawa_ci` sets the
constant in the reported subgrid kinetic energy; neither affects the solution.
`picurv summarize --plot les.cs_effective` renders the coefficient history directly.

**Evidence.** Implemented, with unit coverage in `tests/c/test_les.c`: the model tensor
is checked against its closed form on constant strain, the filtered product is pinned
apart from the product of filtered factors, the procedure returns exactly zero on
uniform flow, and global averaging is checked to give one coefficient per block. The
averaging reduction is checked to be decomposition-independent in
`tests/c/test_mpi_kernels.c`. `examples/decaying_isotropic_turbulence` exercises the
model end to end; on a shortened 32^3 run of it the coefficient field comes out uniform
to roundoff under `averaging.mode: homogeneous`, as averaging over a homogeneous set
must, and `Cs` climbs monotonically from a random initial field. That is a trend check,
not a validation - the run was not carried far enough for `Cs` to settle. Benchmark characterized - `hom02-les-execution-2026-10-09`: on HOM02 at 64^3 the whole-domain `Cs` settles without drift at 0.193-0.196 with homogeneous averaging and 0.181-0.183 with local averaging, and the unmodelled cutoff-band pile-up (+0.72 in mean log10) falls to +0.012 (homogeneous) and +0.024 to +0.038 (local). Externally validated - `wmles-channel-retau1000-werner-2026-10-09`: with homogeneous averaging, `clamp`, `volume_weighted_box` and the Werner wall model, the wall-modelled Re_tau ~ 1000 channel matches Lee & Moser (2015) to 1.1% RMS in bulk-unit mean velocity and to 0.91-1.02 in outer-layer resolved Reynolds shear stress, with `Cs` 0.133. Production exercised - `humphrey-turbulent-bend-wmles-2026-10-09`: global averaging through a turbulent 90-degree duct bend, 17,000 steps over two inlet lengths.

**Limitations.** The procedure needs a developed field to sample, so the coefficient is
held at zero for the first two steps of a run started from rest. With
`averaging.mode: local` the coefficient is noisy and the least-squares closure is
formally inconsistent, since it assumes the coefficient is constant over the averaging
set; prefer `homogeneous` wherever the flow has a homogeneous direction. On HOM02 the settled coefficient is 0.18-0.19, not Lilly's 0.16-0.17, and the resolved energy decay misses the 10% criterion of `hom02-les-accuracy-2026-10-09` during start-up: homogeneous averaging peaks 18% high and ends 10% low, local averaging peaks about 23% high and ends within 2%.

@subsection p07_cap_les_vreman_sub vreman

@anchor p07_cap_les_vreman

**Identity.** `model: vreman` -> `-les 3` -> `VREMAN` -> @ref VremanEddyViscosity.

**What it does.** Vreman (2004): `nu_t = c sqrt(B_beta / (alpha_ij alpha_ij))`, with
`alpha_ij = du_j/dx_i` and `beta_ij` the sum over the cell's three grid directions of the
outer product of the velocity change across the cell in that direction,
`edge_m . grad(u)`. On an aligned Cartesian grid this is Vreman's
`beta_ij = sum_m Delta_m^2 alpha_mi alpha_mj`; on a curvilinear grid the same change is
measured along the cell's own edges, so the model is resolved per direction and does not
depend on the grid's orientation. It vanishes in pure shear and in any locally
two-component flow, so a laminar shear layer gets no eddy viscosity.

**When to choose it.** Wall-bounded or complex geometry with stretched cells and no
homogeneous direction: it needs no test filter, no averaging and no coefficient field,
and it does not collapse a cell that is fine in two directions and coarse in the third
onto one scalar width the way every `filter_width` choice must. Prefer it over
`dynamic_smagorinsky` with `averaging.mode: local`, whose coefficient is noisy and
clipped on such geometry, and over `constant_smagorinsky`, which does not vanish in
laminar shear.

**Parameters it owns.** `vreman_coefficient` -> `-les_vreman_coefficient`, the constant
`c`, default 0.07: Vreman's `c = 2.5 Cs^2` for `Cs = 0.17`, calibrated on decaying
isotropic turbulence.

**Interactions.** `filter_width` is refused, since the
model takes each direction's spacing from the cell's edges rather than from one width;
the parameters of the other models are refused as well. Central convection is used, as
for every LES model. The Clark gradient term is independent and may be combined.

**Storage.** No coefficient field; `nu_t` is recomputed from the resolved gradient every
step and nothing is checkpointed on the model's behalf.

**Diagnostics.** The startup banner reports `Vreman`, its coefficient, and
`per direction (cell edges; filter_width unused)`. With LES diagnostics enabled,
`les_coefficient.csv` records the eddy-viscosity levels and subgrid energy; its
coefficient columns are written as `nan`, because the model carries no Smagorinsky
coefficient.

**Evidence.** Implemented, with unit coverage run by `make unit-les`:
`tests/c/test_les.c` case `wale-and-vreman-kernels` checks the kernel against an
independent evaluation of the published formula, requires zero in pure shear and the
same value when the flow and the cell rotate together, and recovers a turned cell's
edges from its metrics. A three-step flat-channel run completes with the model selected.
Benchmark characterized - `hom02-les-execution-2026-10-09`: on HOM02 it ran to the last DNS spectrum at 64^3 and
32^3 and at 64^3 brought the cutoff-band pile-up from +0.72 to +0.142 in mean log10.

**Limitations.** The constant is an isotropic-turbulence calibration. The model is
purely dissipative: it provides no backscatter. It responds to resolved velocity
gradients, so in a laminar or transitional stretch it is small by design and does not
by itself damp grid-scale oscillation that a non-dissipative convection scheme leaves
behind. It is the least accurate of the four models on HOM02 at 64^3 (`hom02-les-accuracy-2026-10-09`): its low-band spectrum error, 0.107 RMS in log10, misses the 0.1 criterion, and its resolved energy runs 29% high early and ends 16% low.

@subsection p07_cap_les_wale_sub wale

@anchor p07_cap_les_wale

**Identity.** `model: wale` -> `-les 4` -> `WALE` -> @ref WALEEddyViscosity.

**What it does.** Nicoud & Ducros (1999):
`nu_t = (C_w Delta)^2 (S^d_ij S^d_ij)^(3/2) / [(S_ij S_ij)^(5/2) + (S^d_ij S^d_ij)^(5/4)]`,
where `S^d` is the traceless symmetric part of the squared velocity gradient. It
vanishes in pure shear and falls as the cube of wall distance approaching a wall, the
physically correct near-wall behaviour, without a damping function.

**When to choose it.** Wall-resolved LES where the near-wall eddy viscosity should vanish
correctly without a damping function or a dynamic procedure. Against `vreman` it uses one
scalar width, so pair it with `filter_width: scotti` on stretched cells; against
`dynamic_smagorinsky` it needs no test filter or averaging and is well behaved on
geometry with no homogeneous direction.

**Parameters it owns.** `wale_coefficient` -> `-les_wale_coefficient`, the constant
`C_w`, default 0.5, within Nicoud & Ducros's isotropic calibration of 0.55-0.60.

**Interactions.** Takes `filter_width` like the Smagorinsky
models; the parameters of the other models are refused. Central convection is used, as
for every LES model. The Clark gradient term is independent and may be combined.

**Storage.** No coefficient field; `nu_t` is recomputed every step.

**Diagnostics.** The startup banner reports `WALE`, its coefficient and the filter width.
With LES diagnostics enabled, `les_coefficient.csv` records the eddy-viscosity levels, with
its Smagorinsky coefficient columns written as `nan`.

**Evidence.** Implemented, with unit coverage run by `make unit-les`:
`tests/c/test_les.c` case `wale-and-vreman-kernels` checks the kernel against an
independent evaluation of the published formula, requires zero in pure shear, and
requires the same value when the flow rotates. A three-step flat-channel run completes
with the model selected. Benchmark characterized - `hom02-les-execution-2026-10-09`: on HOM02 it ran to the last
DNS spectrum at 64^3 and 32^3, at 64^3 brought the cutoff-band pile-up from +0.72 to
+0.052 in mean log10, and held the low-band error to 0.077.

**Limitations.** Unlike `vreman`, it does not vanish in solid-body rotation. The constant
is an isotropic calibration, it is purely dissipative, and it is small in laminar flow by
design, so it does not by itself damp grid-scale oscillation there. On HOM02 at 64^3 (`hom02-les-accuracy-2026-10-09`) the resolved energy runs 21% high early and ends 13% low.

@section p07_les_width_sec 5.1 Grid Filter Width Entries

`filter_width` sets how each cell's filter width `Delta` is derived from its metrics.
It applies to both LES models, since both scale the eddy viscosity by `Delta^2`.

@htmlinclude generated/capability_inventory_turbulence_les_filter_width.html

@subsection p07_cap_width_cube_root_volume_sub cube_root_volume

@anchor p07_cap_width_cube_root_volume

**Identity.** `les.filter_width: cube_root_volume` -> `-les_filter_width 0`. The default.

**What it does.** Sets `Delta` to the cube root of the cell volume.

**When to choose it.** Near-isotropic cells, where it is exact and cheapest.

**Parameters it owns.** None.

**Interactions.** None beyond scaling `nu_t`.

**Diagnostics.** No dedicated output; its effect appears in the eddy-viscosity level.

**Evidence.** Implemented, covered by `tests/c/test_les.c` case
`filter-width-models-separate-on-stretched-cell`. Benchmark characterized - `hom02-les-execution-2026-10-09`: every isotropic HOM02 run, and the 64 x 64 x 32 width comparison (mean `nu_t/nu` 4.38, against 4.59 for `scotti` and 7.97 for `max_edge`). Externally validated - `wmles-channel-retau1000-werner-2026-10-09`. Production exercised - `humphrey-turbulent-bend-wmles-2026-10-09`.

**Limitations.** Underestimates the width on a stretched cell, because a geometric mean
is dominated by the short directions. On the 2:1 cells of the HOM02 width comparison, under the constant model, it leaves a cutoff-band excess of +0.108 in mean log10.

@subsection p07_cap_width_geometric_mean_sub geometric_mean

@anchor p07_cap_width_geometric_mean

**Identity.** `les.filter_width: geometric_mean` -> `-les_filter_width 1`.

**What it does.** Sets `Delta` to the geometric mean of the cell's extents along its own
grid directions, each the cell volume over the area of the face pair it crosses.

**When to choose it.** Skewed cells, where those extents and the volume disagree. On an
orthogonal cell the product of the extents is the volume, so this equals
`cube_root_volume` exactly and adds nothing.

**Parameters it owns.** None.

**Interactions.** None beyond scaling `nu_t`.

**Diagnostics.** As above.

**Evidence.** Unit verified - the same unit case and
`filter-width-is-independent-of-cell-orientation`, which requires the same width for a
stretched cell before and after rotating it. Benchmark characterized -
`hom02-geometric-mean-equivalence-2026-10-09`: on the 2:1 cells of the HOM02 width
comparison it reproduced `cube_root_volume` in every reduced quantity, and the velocity
fields differed by at most 1.3e-10 relative. The difference comes only from the two
formulas' floating-point paths, because two identical runs on different nodes were
bitwise equal.

**Limitations.** Still a geometric mean, so it shares the cube-root model's optimism on
strongly stretched cells. Measured only on orthogonal cells, where it equals
`cube_root_volume` by construction. Its behaviour on skewed cells, the one place it
differs, has not been run.

@subsection p07_cap_width_max_edge_sub max_edge

@anchor p07_cap_width_max_edge

**Identity.** `les.filter_width: max_edge` -> `-les_filter_width 2`.

**What it does.** Sets `Delta` to the cell's longest extent along its own grid
directions.

**When to choose it.** When the model should act on the largest unresolved scale the cell
can hold: a wall-modelled LES whose near-wall cells are deliberately coarse, a hybrid
hybrid treatment, or a deliberately over-dissipative start-up.

**Parameters it owns.** None.

**Interactions.** None beyond scaling `nu_t`.

**Diagnostics.** As above.

**Evidence.** Implemented, covered by the same unit case. Benchmark characterized - `hom02-les-execution-2026-10-09`: on 64 x 64 x 32 HOM02 cells (aspect ratio 2) under the constant model it gives the largest eddy viscosity of the three widths (mean `nu_t/nu` 7.97, against 4.38 and 4.59) and removes the cutoff-band excess entirely (-0.026 in mean log10).

**Limitations.** The most dissipative of the three; on a near-isotropic grid it
overestimates the width and adds subgrid dissipation the flow does not need. Unsuited to
a wall-resolved LES: a wall-adjacent cell inherits the streamwise spacing as its width,
so its eddy viscosity rises by the square of the cell aspect ratio, which can be several
hundred, exactly where the resolved wall layer has to survive. On that run it ends with the resolved energy 10% above the DNS, where the other two widths end 10-12% below it.

@subsection p07_cap_width_scotti_sub scotti

@anchor p07_cap_width_scotti

**Identity.** `les.filter_width: scotti` -> `-les_filter_width 3` ->
`LES_FILTER_WIDTH_SCOTTI` -> @ref ComputeCellFilterWidth.

**What it does.** Scotti, Meneveau & Lilly (1993): the cube root of the cell's extents
along its own grid directions, multiplied by
`f(a1, a2) = cosh(sqrt((4/27)(ln^2 a1 - ln a1 ln a2 + ln^2 a2)))`, where `a1` and `a2`
are the two shorter extents divided by the longest. `f` is exactly 1 for a cube and grows
with the cell's distortion.

**When to choose it.** A wall-resolved mesh with moderately stretched cells, where
`cube_root_volume` under-reports the unresolved scale and `max_edge` would inflate the
width of every wall-adjacent cell to the streamwise spacing. It sits between the two:
on the Humphrey bend mesh it raises the width by `f = 1.06` at the duct centre, `1.34` at
the cells 5-20 wall layers out where grid-scale oscillation appeared, and `2.1-2.2` in
the wall-adjacent cells - an eddy viscosity 1.1, 1.8 and 4.4-4.8 times the cube-root
value. `geometric_mean` and `cube_root_volume` apply no correction at all.

**Parameters it owns.** None.

**Interactions.** Applies to both Smagorinsky models. It changes the eddy viscosity
only; the Clark gradient term takes its widths from the cell differences themselves and
is unaffected by `filter_width`.

**Diagnostics.** No dedicated output. Its effect appears in the eddy-viscosity field and,
with LES diagnostics enabled, in the `nu_t` levels of the coefficient log; the startup
banner names the resolved width model as `scotti`.

**Evidence.** Implemented, with unit coverage run by `make unit-les`: `tests/c/test_les.c` case
`scotti-filter-width-matches-closed-form` requires `f = 1` for a cube, the closed-form
width for a 1 x 2 x 8 cell, and the same width after rotating it; the
`filter-width-is-independent-of-cell-orientation` case covers the shared extents. Benchmark
characterized - `hom02-les-execution-2026-10-09`: on 64 x 64 x 32 HOM02 cells (aspect ratio 2) its eddy viscosity
sits between the other widths, as its correction factor predicts (mean `nu_t/nu` 4.59,
against 4.38 for `cube_root_volume` and 7.97 for `max_edge`), and its energy decay tracks
`cube_root_volume` within 0.02.

**Limitations.** The derivation assumes the cut-off lies in the inertial range in every
direction. Along the long side of a strongly stretched cell it reaches the
energy-containing scales instead, so the correction loses its basis as aspect ratios
grow. It is still a single width for a cell that is fine in some directions and coarse
in another; a model that weights each direction by its own spacing, such as Vreman's,
addresses that directly. A modest correction may also be too small to control
grid-scale oscillation where the resolved flow supplies little strain. Only a 2:1 aspect ratio has been exercised against a reference.

@section p07_les_avg_sec 5.2 Coefficient Averaging Entries

`averaging.mode` selects the set the two Germano contractions are averaged over before
they are divided. Lilly's closure assumes the coefficient is constant across that set,
so the set should span directions in which the flow really is statistically
homogeneous. Dynamic model only.

@htmlinclude generated/capability_inventory_turbulence_les_averaging_mode.html

@subsection p07_cap_avg_local_sub local

@anchor p07_cap_avg_local

**Identity.** `les.averaging.mode: local` -> `-les_averaging_mode 0`. The default.

**What it does.** Divides the two contractions cell by cell, giving a coefficient field
that varies pointwise.

**When to choose it.** Geometry with no homogeneous direction, where no larger averaging
set can be justified.

**Parameters it owns.** None.

**Interactions.** `averaging.directions` does not apply and is rejected.

**Diagnostics.** The coefficient spread columns in `<run.analysis.metrics>/les_coefficient.csv` show how
noisy the field is.

**Evidence.** Implemented, covered by `tests/c/test_les.c` case
`average-ratio-local-is-pointwise`. Benchmark characterized - `hom02-les-execution-2026-10-09`: on HOM02 at 64^3 it settles at whole-domain `Cs` 0.181-0.183 under all three clipping modes and ends closest to the DNS energy of any configuration (within 2% at t = 5.47).

**Limitations.** The denominator collapses wherever the resolved strain is briefly
small, so the coefficient is noisy, and the least-squares derivation is formally
inconsistent because the coefficient it assumes constant is not.

@subsection p07_cap_avg_homogeneous_sub homogeneous

@anchor p07_cap_avg_homogeneous

**Identity.** `les.averaging.mode: homogeneous` -> `-les_averaging_mode 1`.

**What it does.** Averages both contractions over the homogeneous directions, then
divides. The directions come from `averaging.directions` when given, and otherwise from
the case's resolved periodicity, which the loader derives from the boundary pairs and
rejects the case unless opposite faces, and all blocks, agree on. A triply periodic box therefore yields one coefficient for the
whole domain, and a channel periodic in `i` and `k` yields a wall-normal profile, in
both cases with no extra configuration.

**When to choose it.** Whenever the flow has a homogeneous direction. This is the mode
the dynamic procedure was derived for.

**Parameters it owns.** `averaging.directions` -> `-les_averaging_directions`, a subset
of `[i, j, k]` overriding the periodic default.

**Interactions.** Naming a direction the case does not declare `PERIODIC` is accepted
with a warning, since homogeneity is the user's claim to make. Requesting this mode with
neither periodic pairs nor an explicit list is rejected.

**Diagnostics.** `cs_effective` in `<run.analysis.metrics>/les_coefficient.csv` is the whole-domain value
regardless of mode, so it stays comparable across modes.

**Evidence.** Implemented, covered by `tests/c/test_les.c` cases
`homogeneous-averaging-derives-periodic-axes` and
`average-ratio-retains-unaveraged-direction`. Benchmark characterized - `hom02-les-execution-2026-10-09`: whole-domain `Cs` 0.193-0.196 on HOM02 at 64^3, identical to `global` there. Externally validated - `wmles-channel-retau1000-werner-2026-10-09`, averaging over the channel's two periodic directions.

**Limitations.** Averaging over a direction the flow is not homogeneous in smears real
spatial variation into a single number.

@subsection p07_cap_avg_global_sub global

@anchor p07_cap_avg_global

**Identity.** `les.averaging.mode: global` -> `-les_averaging_mode 2`.

**What it does.** Averages both contractions over the entire block, giving one
coefficient per block per update.

**When to choose it.** A domain you know is homogeneous but have not declared periodic.
Where the domain is periodic in all three directions, `homogeneous` reaches the same
answer without asserting anything the boundary conditions do not already say.

**Parameters it owns.** None.

**Interactions.** `averaging.directions` does not apply and is rejected.

**Diagnostics.** As above.

**Evidence.** Implemented, covered by `tests/c/test_les.c` cases
`average-ratio-divides-summed-fields` and
`dynamic-procedure-global-average-is-uniform`, and by the decomposition-independence
case in `tests/c/test_mpi_kernels.c`. Benchmark characterized - `hom02-les-execution-2026-10-09`: identical to `homogeneous` to every printed digit on the triply periodic HOM02 box, as it must be. Production exercised - `humphrey-turbulent-bend-wmles-2026-10-09`: one coefficient for the whole turbulent 90-degree bend, `Cs` about 0.07.

**Limitations.** Discards all spatial variation in the coefficient, which is wrong
wherever the flow is inhomogeneous.

@section p07_les_clip_sec 5.3 Coefficient Limiting Entries

`clipping.mode` bounds the coefficient the contraction produces. Dynamic model only.

@htmlinclude generated/capability_inventory_turbulence_les_clip_mode.html

@subsection p07_cap_clip_clamp_sub clamp

@anchor p07_cap_clip_clamp

**Identity.** `les.clipping.mode: clamp` -> `-les_clip_mode 0`. The default.

**What it does.** Restricts the coefficient to `[0, max_cs^2]`.

**When to choose it.** The conservative default, and the safe choice when a run is at
risk of a diverging coefficient.

**Parameters it owns.** `clipping.max_cs` -> `-les_clip_max_cs`, a ceiling on `Cs` and
not on the stored coefficient. Defaults to 0.3, roughly twice the physical value, so it
catches divergence without shaping the ordinary distribution.

**Interactions.** Removes backscatter, so the total-viscosity floor never engages from
below.

**Diagnostics.** `limited_fraction` in `<run.analysis.metrics>/les_coefficient.csv` reports the volume
fraction the clip modified. A ceiling that is doing nothing reads near zero.

**Evidence.** Implemented, covered by `tests/c/test_les.c` case
`clip-model-coefficient-modes`. Benchmark characterized - `hom02-les-execution-2026-10-09`, under homogeneous and local averaging. Externally validated - `wmles-channel-retau1000-werner-2026-10-09`. Production exercised - `humphrey-turbulent-bend-wmles-2026-10-09`.

**Limitations.** Discarding the negative tail is not neutral: the positives that would
have cancelled it survive, so the mean subgrid dissipation is biased upward.

@subsection p07_cap_clip_clip_negative_sub clip_negative

@anchor p07_cap_clip_clip_negative

**Identity.** `les.clipping.mode: clip_negative` -> `-les_clip_mode 1`.

**What it does.** Discards negative coefficients but imposes no ceiling.

**When to choose it.** When backscatter is not wanted but a ceiling would distort a
coefficient you have reason to trust at large values.

**Parameters it owns.** None; `clipping.max_cs` imposes no bound here, and naming it under this mode is rejected rather than ignored.

**Interactions.** As for `clamp`.

**Diagnostics.** As for `clamp`.

**Evidence.** Implemented, covered by the same unit case. Benchmark characterized - `hom02-les-execution-2026-10-09`: under local averaging on HOM02 at 64^3 it ran to the end, settled at whole-domain `Cs` 0.182, and differs from `clamp` by at most 0.01 in energy-decay error.

**Limitations.** Carries the same upward bias in mean dissipation as `clamp`, without
the divergence guard.

@subsection p07_cap_clip_none_sub none

@anchor p07_cap_clip_none

**Identity.** `les.clipping.mode: none` -> `-les_clip_mode 2`.

**What it does.** Keeps the signed coefficient, so cells where the resolved scales are
receiving energy from the unresolved ones - backscatter - are represented rather than
zeroed.

**When to choose it.** When the physics of backscatter matters, or when the upward bias
the clipping modes introduce in mean dissipation is itself the thing under study.

**Parameters it owns.** None directly, but it is the mode that makes
`clipping.min_viscosity_ratio` -> `-les_min_viscosity_ratio` load-bearing: the total
viscosity is floored at `ratio * nu`, which bounds the quantity that actually has to
stay positive for the momentum operator to remain well posed.

**Interactions.** The stored coefficient field becomes signed. Anything reading `CS`
must expect negative values.

**Diagnostics.** `backscatter_fraction` in `<run.analysis.metrics>/les_coefficient.csv` reports the volume
fraction with a negative coefficient, which is exactly what the other two modes discard.

**Evidence.** Implemented, covered by `tests/c/test_les.c` cases
`clip-model-coefficient-modes` and `eddy-viscosity-floor-bounds-total-viscosity`. Benchmark characterized - `hom02-les-execution-2026-10-09`: under local averaging on HOM02 at 64^3, keeping the signed coefficient, the run stayed stable to the last DNS spectrum and ended within 1% of the DNS energy.

**Limitations.** A locally averaged coefficient is negative at a large fraction of
points in developed turbulence, so this mode leans hard on the viscosity floor. Pair it
with `averaging.mode: homogeneous`, where the averaged coefficient is negative only when
the whole homogeneous set is backscattering on balance. Stability has been shown for one decaying isotropic flow only.

@section p07_wall_laws_sec 6. Test-Filter and Wall-Function Entries

@htmlinclude generated/capability_inventory_turbulence_les_test_filter.html

@subsection p07_cap_filter_volume_weighted_box_sub volume_weighted_box

@anchor p07_cap_filter_volume_weighted_box

**Identity.** `les.test_filter.kernel: volume_weighted_box` -> `-les_test_filter_kernel 0`.
Accepted spelling: `box`. The default.

**What it does.** Averages the 3x3x3 stencil with cell-volume weights, so neighbouring
cells of different size contribute in proportion to the volume they represent. Makes no
assumption about which directions are homogeneous, and excludes solid cells.

**When to choose it.** The general-purpose choice, and the only defensible one on a
geometry with no homogeneous direction.

**Parameters it owns.** None. `test_filter.width_ratio` belongs to the block, not to the
kernel, and applies to either kernel.

**Interactions.** Consulted only by @ref p07_cap_les_dynamic_smagorinsky "dynamic_smagorinsky".

**Diagnostics.** No dedicated output; its effect reaches
`<run.analysis.metrics>/les_coefficient.csv` through the coefficient.

**Evidence.** Implemented, covered by `tests/c/test_solver_kernels.c`, which checks that
it preserves a constant field and returns zero when the stencil is entirely solid. Every dynamic run of three campaigns used it, at width ratio 2: benchmark characterized - `hom02-les-execution-2026-10-09`; externally validated - `wmles-channel-retau1000-werner-2026-10-09`; production exercised - `humphrey-turbulent-bend-wmles-2026-10-09`.

**Limitations.** Less accurate than a Simpson stencil where one is admissible.

@subsection p07_cap_filter_simpson_ik_sub simpson_ik

@anchor p07_cap_filter_simpson_ik

**Identity.** `les.test_filter.kernel: simpson_ik` -> `-les_test_filter_kernel 1`.

**What it does.** Applies a two-dimensional Simpson stencil across the central eta-plane
of the 3x3x3 neighbourhood, weighting the nine samples 1, 4, and 16. Volume weights are
not used: the stencil assumes uniform spacing in the plane it averages over.

**When to choose it.** A plane channel or any flow homogeneous in xi and zeta, where the
higher-order stencil is both admissible and more accurate.

**Parameters it owns.** None.

**Interactions.** The homogeneity assumption is now checked rather than trusted:
selecting this kernel without declaring both xi and zeta `PERIODIC` is rejected during
validation. `test_filter.width_ratio` applies to the two directions the stencil filters
and leaves eta at the grid width, so the dynamic procedure uses alpha = ratio^(4/3) here
rather than the box filter's ratio^2. The default ratio 2 therefore gives a cube-root
width ratio of 4^(1/3), about 1.59.

**Diagnostics.** As above.

**Evidence.** Unit verified - `make unit-les`: `tests/c/test_solver_kernels.c` checks the
stencil alongside the box filter, and `tests/c/test_les.c`
(`dynamic-procedure-simpson-ratio-counts-filtered-directions`) runs the dynamic procedure
on a linear field and requires the coefficient to scale as 1/(ratio^(4/3) - 1), which the
former squared-ratio weighting fails. Benchmark characterized - `hom02-simpson-ik-2026-10-09`:
on HOM02 the former weighting halved the dynamic coefficient against the box filter (0.091
against 0.194) and left a +0.39 cutoff-band pile-up; weighted as a two-direction filter it
gives 0.168 and +0.12, and runs to the last DNS spectrum. Externally validated -
`wmles-channel-retau1000-simpson-2026-10-09`: on the wall-modelled Re_tau ~ 1000 channel, with
the corrected weighting, u_tau is 2.5% above Lee & Moser, the bulk-unit mean velocity is
within 0.8% RMS, and the outer-layer resolved shear stress is 0.97-1.01 of the reference;
the outer u' excess falls from 16% under the former weighting to 6%.

**Limitations.** Averages over only the central eta-plane, so it ignores variation in
the wall-normal direction entirely; that is the point on a channel and wrong anywhere
else. Even corrected, it is less dissipative than the box filter: on the channel it carries
about 20% less eddy viscosity and 6% more outer u', and on isotropic turbulence ten times
the box filter's cutoff pile-up. The channel criteria do not discriminate test filters,
because the wall model sets the friction velocity; the corrected default was represented
there by a width ratio equal to it within 1.6e-6 in alpha, not run on the corrected build.

@htmlinclude generated/capability_inventory_turbulence_wall_function.html

A wall model supplies the stress of a boundary layer the mesh does not resolve, so it is
only meaningful when the unresolved motions are modelled somewhere. One pairing is
therefore refused before a run starts.

- **No turbulence model.** A wall model with LES off is refused. This solver has no
  implicit-LES scheme to stand in for the missing closure: its convection is QUICK, whose
  numerical dissipation is linear and upwind-biased rather than a limiter-based truncation
  error standing in for a subgrid stress. Enable LES, or resolve the wall and switch the
  wall function off.

A wall model on a laminar case is refused for the same reason from the other direction:
these laws describe a turbulent boundary layer, and below transition there is no inertial
region for them to represent.

**How the model acts.** Every model here is a stress boundary condition. On each wall-face
element the law is evaluated from the resolved velocity of the reference cell - the second
cell from the wall - relative to the wall, at that cell's wall distance, and gives the
friction velocity `u_tau`. The wall face then carries the kinematic shear stress
`u_tau^2`, directed against the reference cell's wall-parallel motion, in place of the
gradient flux across the first cell; the wall stays impermeable. The resolved velocity is
never modified, so the momentum equation, the subgrid closure, the dummy cells and every
other boundary condition read the same near-wall field. A cell along an edge of the domain,
beside two walls, has one element on each, with its own reference cell and stress. A rank
must own at least three nodes normal to each wall it serves, so the reference cell is in its
block. `picurv validate` and `picurv run` refuse such a layout before launch, and the
automatic decomposition avoids one (@ref p05_decomposition_ssec); the solver also stops at the
first wall pass if one reaches it.

@anchor p07_wall_restart

**Across a restart.** A wall model keeps no history. Its friction velocity is written to
every checkpoint as `Utau`, for scoring and post-processing; the wall stress is derived
state and is not. On restart the first boundary pass recomputes both from the restored
velocity, so a restarted run continues with the same law without any carried state.

@subsection p07_cap_wall_log_law_sub log_law

@anchor p07_cap_wall_log_law

**Identity.** `turbulence.wall_function.model: log_law` -> `-wallfunction`. Accepted
spelling: `loglaw`. It is also the default when `wall_function.enabled` is true and no
model is named.

**What it does.** Imposes the wall stress of the law of the wall, `u+ = y+` in the viscous
sublayer and `u+ = ln(E y+)/kappa` above it, with `kappa = 0.41` and `E = exp(kappa (B -
dB))`, `B = 5.5` and `dB` the roughness shift. The two branches switch where they meet, near
`y+ = 11.5` for a smooth wall, so the profile is continuous and each reference speed has a
single friction velocity, found by Newton iteration kept on the positive root.

**When to choose it.** When the near-wall grid is too coarse to resolve the sublayer and
you accept a modelled wall stress rather than a computed one.

**Parameters it owns.** `wall_function.roughness_height` -> `-wall_roughness`.

**Interactions.** Configured independently of the LES closure - enabling a turbulence model
does not imply a wall function, and vice versa. The wall handler itself remains
@ref p44_cap_noslip "noslip" (or a moving wall, whose velocity the law's relative velocity is
taken against); the wall function changes how the stress is imposed, not the BC selection. A
@ref p44_cap_free_slip "free_slip" wall exerts no stress, so the wall function is not
applied there. The dynamic subgrid procedure leaves the first cells beside a modelled wall
out of its averages (@ref 72_LES_Turbulence_Closure).

**Diagnostics.** The startup banner reports whether wall functions are enabled and the
configured roughness height. Every timestep appends one row to
`<run.analysis.metrics>/wall_model.csv` - the wall-face mean, spread, minimum and maximum
of the friction velocity over the wall-face elements, the mean and maximum first-cell y+,
the mean wall distance, `nu_wall_over_nu_mean`, and the wall face and cell at which each
maximum occurs - and logs the mean friction velocity and y+ to the console.

The same row is checked against the range the selected law supports: mean first-cell y+
from 30 to 300 for `log_law`, at most 300 for `werner`, and at most 1000 for `cabot`.
Each step outside it logs a warning, and ten consecutive steps outside it stop the run;
a step back in range resets the count, so a startup transient survives where a
mis-sized first cell does not. A maximum y+ above the range is reported once, with its
location, without stopping the run.

**Evidence.** Unit verified - `make unit-runtime`, `make unit-boundaries`,
`make unit-poisson-rhs`. `tests/c/test_runtime_kernels.c` covers the law and its root-find,
checked to invert itself, to be continuous and increasing across the sublayer edge
(`wall-law-branches-are-continuous`), and to stay positive on rough walls
(`log-law-friction-velocity-stays-positive-on-rough-walls`). `tests/c/test_boundaries.c`
checks that the integration stores a friction velocity that inverts the law at the
reference cell's distance, stores `u_tau^2` along the flow in the face's dummy cell, leaves
the resolved velocity untouched, and gives an edge cell one independent stress per wall;
`tests/c/test_poisson_rhs.c` checks that the viscous operator applies that stress on the
wall face. Reference verified - `wmles-channel-retau1000-loglaw-stressbc-2026-11-12`: the
wall-modelled channel at Re_tau ~ 1000 (32 x 20 x 48 cells, first cell at y+ ~ 50) meets
every criterion fixed beforehand against Lee & Moser, with `u_tau` within 0.21%, `U+` within
0.15 over y+ 100-500 and the resolved shear stress within 0.91-0.95 of the DNS in the outer
layer.

**Limitations.** Validity depends on the first cell falling in the logarithmic region.
Only the wall-face mean y+ stops a run; a local maximum outside the region is reported once
but not stopped. Above `y+ = 300` the law is extrapolated for the friction velocity.
`roughness_height` has no reference-flow evidence.

@subsection p07_cap_wall_werner_sub werner

@anchor p07_cap_wall_werner

**Identity.** `turbulence.wall_function.model: werner` -> `-wallfunction 2`. Accepted
spelling: `werner_wengle`.

**What it does.** Imposes the wall stress of the Werner-Wengle power-law profile: linear
below the sublayer edge, `u+ = 8.3 (y+)^(1/7)` above it, the edge being where the two meet,
`8.3^(7/6) = 11.8102` (the commonly quoted 11.81 rounded). The stress comes from inverting
the profile at the reference point, the centre of the second cell from the wall, where the
resolved speed is a point value; the inverse is closed form in both branches, with no
root-find.

**When to choose it.** When the first cell may fall inside or near the viscous sublayer,
where a pure log law has no valid branch. Its explicit form also avoids the inner
iteration the log law needs, which matters for a matrix-free Jacobian: an iterative inner
solve makes the residual only piecewise smooth.

**Parameters it owns.** None. It has no roughness formulation, so `roughness_height` is
rejected rather than accepted and ignored - a rough wall is not representable through
this model.

**Interactions.** As for @ref p07_cap_wall_log_law "log_law".

**Diagnostics.** As for @ref p07_cap_wall_log_law "log_law"; the banner reports the
selected model by name.

**Evidence.** Unit verified - `make unit-runtime`, `make unit-boundaries`,
`make unit-poisson-rhs`. In `tests/c/test_runtime_kernels.c`, `find_utau_Werner` inverts
`u_Werner` exactly at y+ from 2 to 500, across the switch, and the profile is continuous and
increasing there (`wall-law-branches-are-continuous`). The integration and the wall-face
stress are covered as for @ref p07_cap_wall_log_law "log_law", in `tests/c/test_boundaries.c`
and `tests/c/test_poisson_rhs.c`. In the Re_tau ~ 1000 channel of the `log_law` record, run
alongside it, `werner` meets every criterion except the friction velocity, which is 3.36%
above Lee & Moser against a 3% bound (product `channel-ret1000_wm-matrix_v2`). In the
turbulent 90-degree duct bend at Re 40,000 every step converges and the mean velocity at six
measured stations differs from NASA CR-3367 by 0.04-0.08 bulk velocity RMS (product
`humphrey-bend_turbulent-stressbc_v1`). Neither is a measurement record.

**Limitations.** No roughness. The power-law constants are fixed, and the model carries
no pressure-gradient term, so it describes an equilibrium layer only; no implemented
model handles a non-equilibrium layer correctly (see `cabot`). Its friction velocity in the
Re_tau ~ 1000 channel is about 3% high.


@subsection p07_cap_wall_cabot_sub cabot

@anchor p07_cap_wall_cabot

**Identity.** `turbulence.wall_function.model: cabot` -> `-wallfunction 3`.

**What it does.** Applies Cabot's wall model, which integrates a mixing-length eddy
viscosity across the wall layer rather than assuming a profile shape.

@warning **`cabot` is known-defective.** As implemented, its pressure-gradient term makes
the wall stress unreliable: on the Re_tau ~ 1000 channel it put the friction velocity
22% low (see Limitations). The runtime still accepts it.

**When to choose it.** Not for results. It is meant for near-wall flow that departs
from equilibrium, but use `werner` or `log_law` instead until the pressure-gradient
term is corrected.

**Parameters it owns.** None currently.

**What it needs.** Cabot's departure from an equilibrium profile is driven by the
wall-parallel pressure gradient, which is taken from the resolved pressure at the
near-wall cell through @ref ComputeScalarFieldDerivatives. The pressure is the previous
projection's, the same lag every other explicit use of it carries.

**Interactions.** As for @ref p07_cap_wall_log_law "log_law".

**Diagnostics.** As for @ref p07_cap_wall_log_law "log_law".

**Evidence.** Implemented, with unit coverage run by `make unit-runtime` and
`make unit-boundaries`: `find_utau_Cabot` and `u_Cabot` in
`tests/c/test_runtime_kernels.c`. The integration that dispatches to it is covered in
`tests/c/test_boundaries.c`. The one reference-flow comparison failed:
`wmles-channel-retau1000-cabot-2026-10-09`. Restarted on the wall-modelled Re_tau ~ 1000
channel from a state werner held at u_tau 0.0514, it gave 0.039 from the first step, with
3.4 times werner's cell-to-cell scatter, and it was cancelled before its statistics window.

**Limitations.** Not usable as implemented. The pressure-gradient term integrates the
instantaneous resolved gradient across the layer up to the reference cell, without the
convective terms that balance it in the full boundary-layer equations; on the channel it
was +-38% of the reference velocity and gave a negative stress in a third of wall cells.
That sign is now kept - the stress then acts along the reference flow - but the term itself
is unchanged, and under a moderate adverse gradient the friction-velocity iteration loses
its upper root and falls to a small one. Evaluated offline on the same channel state, the
relation without its pressure term gives -2.6%. The wall-layer integrals use a mapped
Simpson rule, clustered toward the wall, accurate to 0.2% up to y+ = 1000. No roughness formulation,
so `roughness_height` is rejected rather than accepted and ignored. The mixing-length
constant is fixed.

@section p07_bc_sec 7. boundary_conditions

Syntax: a list of 6 face entries, one per face.

Supported face names:
- `-Xi`, `+Xi`, `-Eta`, `+Eta`, `-Zeta`, `+Zeta`

Supported type/handler combinations:
- `INLET` + `prescribed_velocity`, with `source` and optional `constraints` (`scale`,
  `bulk_velocity`) on the entry rather than under `params`:
  - expression: `source.expression` with `components: normal | cartesian | curvilinear`
    and optional `constants`
  - file-backed: `source.type: file`, `source.path`
  - field-sliced: `source.type: field_slice`, `source.field_file`, `source.grid_file`, `source.slice`
  - field-sliced sources default to `generators/profile.gen`; optional `source.script`
    selects a compatible override
  - The top-level `constants:` maps names to numbers every source may use; `rho` and `nu` come
    from `properties.fluid`.
  - An expression may draw `uniform()` and `normal()`, per face cell and step on a face
    (@ref p44_cap_prescribed_velocity) and per cell in an initial field (@ref p33_source_ssec).
    The top-level `source_random_seed` (`-source_random_seed`, integer `0`..`2147483647`, default
    `12345`) seeds them, apart from the particles' `random_seed`.
  - `source` may instead name an entry of the top-level `sources:` mapping, which an
    initial condition can share
- `OUTLET` + `conservation`, which copies the velocity beside it and corrects the total to match
  the inflow. It lets no flow in: an element whose copied flux points into the domain is set to
  zero flux and the rest are scaled to keep the total (@ref p44_cap_conservation)
- `WALL` + `noslip`
- `WALL` + `moving`, with a velocity `source` along the wall (@ref p44_cap_moving)
- `WALL` + `free_slip` (also a plane of symmetry; the former `symmetry` type is retired)
- `PERIODIC` + `geometric`
- `PERIODIC` + `constant_flux` (`target_flux`, optional `enforce_seam_flux`; `apply_trim` is a deprecated alias)
- `PERIODIC` + `initial_flux` (no params; optional `enforce_seam_flux`) - target measured from the initial condition

All six faces must be explicitly provided for each block.
For detailed handler semantics, validation constraints, and C dispatch path, see **@ref 44_Boundary_Conditions_Guide**.

Optional per-face key `particle_policy: reflect | remove | wrap` sets what a particle
crossing that face becomes. The default comes from the handler: both wall handlers reflect, the
inlet and outlet handlers remove, the periodic handlers wrap, and an inlet with `particles`
reflects. `wrap` is accepted on `PERIODIC` faces only, and they accept nothing else. See
@ref p44_ppol_sec.

Optional key `particles: {particles_per_cell, fields}` on an `INLET` face of block 0 injects
particles every step, in proportion to the flow. See @ref p45_inject_sec.

Optional key `fluctuations: {reynolds_stress, length_scales, time_scale}` on a
`prescribed_velocity` `INLET` adds synthetic turbulence by digital filtering:
`reynolds_stress` maps `uu vv ww uv uw vw` to [m^2/s^2] expressions without `t`,
`length_scales` is two lengths [m] along the face's tangential axes, and `time_scale` is a
time [s]. Its state is checkpointed. See @ref p44_cap_prescribed_velocity.

Pulsatile expression example:

```yaml
- face: "-Zeta"
  type: INLET
  handler: prescribed_velocity
  source: {components: normal, expression: "16*xi*(1-xi)*eta*(1-eta)"}
  constraints: {bulk_velocity: "1.0*(1 + 0.3*sin(2*pi*t))"}
```

The exact rectangular-duct profile is an expression too: @ref p33_closed_form_ssec gives its series.

For a `field_slice` source, `picurv run --solve` extracts the dimensional `.picslice`, writes
`profile.info`, stages the solver-scale `.picslice`, and passes the existing
`source_file` key to the C runtime. Use `picurv precompute --case ...` to create
the same deterministic artifacts without launching the solver.

Field-sliced profile example:

```yaml
- face: "-Zeta"
  type: INLET
  handler: prescribed_velocity
  source:
    type: field_slice
    field_file: inputs/reference_fields/Ucat.dat.reference.yml  # picurv inputs import reference-field <old_run>/.../Ucat.dat --mode reference
    grid_file: inputs/grids/old_grid.run                       # picurv inputs import grid <old_run>/inputs/grid/grid.run --name old_grid.run
    source_case: config/old_case.yml                          # A copy of the old case.yml
    slice:
      face: "+Zeta"
      orientation: opposite
```

`field_slice` uses Python preprocessing to write a dimensional PICSLICE; the C runtime still
sees only the staged `source_file`. With `components: cartesian` it keeps each slot's velocity
rather than its normal speed, and `field_files` with `frame_interval` records a plane over time
(@ref p44_picslice_ssec).

@section p07_bodies_sec 7.1 immersed_bodies

**Status: experimental.** An optional list of closed surfaces standing in the grid, one entry per
body. A body does not move.

```yaml
immersed_bodies:
  - name: cylinder
    surface:
      type: file
      path: inputs/surfaces/cylinder.stl     # or a list of files that close together
      scale: 0.001                           # file units to metres; default 1
    transforms:                              # default none
      - "rotate:axis=y,deg=90,about=origin"
      - "translate:dx=0.5,dy=0.5,dz=0.8"
    fluid_side: outside                      # default; inside when the surface holds the flow
    surface_velocity:                        # default at rest [m/s]
      expression: {v: "-4*(z-0.8)", w: "4*(y-0.5)"}
```

| Key | Meaning |
| --- | --- |
| `name` | Letters, digits, `_` and `-`; labels the body's files and log lines. Unique. |
| `surface` | Where the surface comes from; the entries below own its keys. |
| `transforms` | Placement in metres, applied in order after `scale`: `anchor`, `translate`, `scale`, `rotate` and `mirror`, written and behaving as in @ref p48_cap_xform_sec. `rotate` turns about the body's bounding-box centre unless `about` says otherwise. |
| `fluid_side` | `outside` for flow around the body, `inside` for flow within it, as in a pipe. |
| `surface_velocity` | Velocity of the surface along itself. Not a domain-wall condition. |

**Surface velocity.** `surface_velocity` is the velocity at which the surface moves along itself, such as
a cylinder turning about its own axis; the body stays where it is. It is a `source`
(@ref p33_source_ssec) in the cartesian frame, or the name of one under `sources:`, reads `x`, `y`, `z` and `t`, and is
evaluated at each cell's surface point, again on each step if it reads `t`. A velocity that points through the
surface by more than a fifth of its largest speed is refused when the run starts.

**Placement.** The surface and the grid share one coordinate system in metres. Nothing is centred
or fitted. `picurv validate` and staging print the body's extent beside the grid's, and refuse a
body that misses the grid. A body may reach past the grid, and must do so where it spans a
periodic axis: it is not wrapped around the seam. `<run.inputs>/surfaces/<name>.stl` holds the
placed surface in metres, to view beside the grid.

**Several bodies.** A cell is fluid only if every body has it on its fluid side, so a sphere in a
pipe is `outside` on the sphere and `inside` on the pipe. Each cell next to a body belongs to the
nearest one.

**What setup does.** Once per run, from the surfaces:

1. `SurfaceDistance` gets the distance from every cell centre to the nearest surface, positive in the fluid.
2. `CellType` is 2 (solid) where the centre is in or on a body; 1 where the centre is in the fluid
   and any of the 26 neighbours is solid, or more than three of the six face neighbours are not
   fluid; and 0 (fluid) elsewhere.
3. Each coarser multigrid level is blocked where a cell covers no fluid.
4. Every cell of type 1 records its nearest surface point and up to three neighbouring donor cells
   around the point where the wall normal through the cell crosses the next plane of cell centres.

**Effect on the flow.** The momentum and pressure equations are solved in fluid cells. The velocity of a
cell of type 1 is set in every boundary pass, by all three momentum solvers, on a straight line from
the surface to its donors:

\f[ \mathbf{u}_{cell} = \mathbf{u}_{surface} + \frac{\text{wall distance}}{\text{donor distance}}
\left( \sum_{donors} \text{weight} \, \mathbf{u}_{donor} - \mathbf{u}_{surface} \right) \f]

Each face of such a cell takes the mean velocity of its two cells. A fluid cell beside it is computed
from its faces and can be a donor, so the sequence is repeated six times per pass.

Before the pressure solve, the net flux into each body is removed, spread over its faces by area; a
closed surface that stays in place passes none. The pressure solve then leaves those fluxes alone, so the fluid
cells beside a body conserve mass as well as any other. After it, the cells of type 1 get their
donors' velocity and pressure once more. An initial condition, or a checkpoint from a run whose
bodies differ, has the velocity inside the bodies set to zero.

**Accuracy.** The straight line assumes the donors lie where the velocity is linear in wall distance: in
laminar flow a grid that resolves the wall layer, in turbulent flow the viscous sublayer. No wall
model or LES treatment applies at a body.

Steady laminar flow between two cylinders, the inner one turning, was compared with its exact solution on 32,
64, 128 and 256 uniform cells a side, on the local debug build. The rms velocity error in the fluid
cells fell with order 1.8, 2.0 and 2.0, and the pressure error with order 1.9, 1.8 and 1.6. The error
of `torque` fell from 2.4 percent to below 0.1 percent on both cylinders; that of `surface_torque`
only to 2.3 percent on the inner cylinder, of 102 cells across, and 1.1 percent on the outer. In that flow
nothing moves toward a surface, so it does not test that part of the velocity.

Steady flow past a cylinder in a channel at Reynolds number 20 (the DFG benchmark 2D-1, drag
coefficient 5.580) was computed with 5.4, 7.8, 10.7 and 15.6 cells across the cylinder, on the same build. The drag of
`pressure_force` and `viscous_force` is 20.6, 15.2, 9.0 and 4.8 percent high, and with `momentum_inflow` 19.3,
13.5, 8.0 and 4.2. The drag of the `surface_` columns is 27.3, 22.6, 20.3 and 16.5 percent low:
momentum is not conserved in the cells whose velocity is interpolated, so what the surface feels there is not what
the fluid loses. Use the `surface_` columns for the split between pressure and friction along the surface, not
for the total. The lift, 0.011 in the benchmark, is not resolved on these grids.

A steady state is reached slowly where \f$ \nu \, \Delta t / h^2 \f$ is large: the pressure update then
takes many steps to settle the small scales. Between those cylinders on 64 cells a side, a time
step of 0.005 s (a ratio of 1) settled within 1 s of flow time, and one of 0.05 s had not
settled as far after 5 s, on the way to the same state.

**Diagnostics.** The startup banner lists each body with its solid cells, the cells next to it, those in
pockets and those with fewer than three donors. A body that holds no cell centre, and lost donors,
are warnings. `LOG_IMMERSED_BOUNDARY_CELLS` in `logging.enabled_functions` with `verbosity: VERBOSE`
prints every cell next to a body with its wall point and donors. `CellType` is in every checkpoint.
`Continuity_Metrics.csv` counts every fluid cell, those beside a body included.

`<run.analysis.metrics>/immersed_bodies.csv` (`picurv summarize --table immersed-bodies`) has one row per step and body:

| Column | Meaning |
|---|---|
| `area` [m^2] | Area of the grid faces between fluid cells and the cells next to the body |
| `net_flow_removed` [m^3/s] | Net flow into the body that was removed before the pressure solve |
| `correction_speed` [m/s] | That flow over `area` |
| `pressure_force_{x,y,z}` [N] | Force of the fluid's pressure on the body, through those grid faces |
| `viscous_force_{x,y,z}` [N] | Force of the viscous stress on the body, through the same faces |
| `torque_{x,y,z}` [N m] | Torque of both forces about the origin of the coordinates |
| `momentum_inflow_{x,y,z}` [N] | Momentum per second that the flow carries through the same faces towards the body; in neither force |
| `wetted_area` [m^2] | Area of the surface inside the domain and outside the other bodies |
| `surface_pressure_force_{x,y,z}` [N] | Force of the pressure, summed over that surface instead |
| `surface_friction_force_{x,y,z}` [N] | Force of the friction on that surface |
| `surface_torque_{x,y,z}` [N m] | Torque of both surface forces about the origin |

**Force and torque.** The force on a body is summed over the grid faces between fluid cells and the
cells of type 1 beside it. Each face takes the pressure of its fluid cell and the viscous stress
\f$ \mu (\nabla \mathbf{u} + \nabla \mathbf{u}^T) \f$ at its cell of type 1, whose differences leave out solid cells and
cells outside the domain. The faces lie up to two cells off the surface, so the flow through them is not
zero: `momentum_inflow` is what it carries, by the mean velocity of the two cells. The viscosity is the
molecular one. The torque about another point \f$ \mathbf{c} \f$ is the recorded one less
\f$ \mathbf{c} \times \mathbf{F} \f$.

The `surface_` columns sum over the body's surface. Setup cuts it into pieces no longer than the thinnest side of
the cells beside it, clips them at the domain faces and leaves out what another body covers. A cylinder that
extends past a periodic span therefore counts one span. Each piece takes the pressure of the nearest
cell of type 1, and the friction \f$ \mu \, \partial \mathbf{u} / \partial n \f$ of the straight line that
sets that cell's velocity, without its part along the normal; a `surface_velocity` adds
\f$ \mu \nabla_s (\mathbf{u}_{surface} \cdot \mathbf{n}) \f$, which cancels the friction of fluid that turns with a
body. The slope is first-order accurate in the cell size. A surface with needle-thin
triangles, or one that extends far past the domain, is cut into many more pieces than its wetted part
needs, which lengthens setup.

**Refused.**
- A surface that is open, branches, or changes winding, with a place in metres.
- Bodies that leave no fluid, or cut the fluid into regions that do not connect. The pressure solve
  removes one constant, so it cannot hold two separate regions.
- Particles in the same case. A particle does not see a body and would cross it.

**Restart.** The case, not the checkpoint, sets the cell types: a body added, moved or removed takes
effect. A checkpoint whose types differ is accepted with a warning that counts the cells. `--continue` reuses the surface staged in the run.

Mappings: `-immersed_body_count`, and for body `n` `-immersed_body_<n>_name`,
`-immersed_body_<n>_surface_file` (the staged PICSURF, in solver units),
`-immersed_body_<n>_fluid_side` and `-immersed_body_<n>_surface_velocity_{frame,expr_<c>}`.

@htmlinclude generated/capability_inventory_immersed_surface_type.html

@subsection p07_cap_surface_file_sub file

@anchor p07_cap_surface_file

**Identity.** `immersed_bodies[].surface.type: file`.

**What it does.** Reads one STL file, or several that together close one surface, ASCII or binary. `picurv` joins corners closer than one millionth of the surface's size, checks that every edge belongs to two triangles wound opposite ways, winds the surface outward, places it, and stages it as `<run.inputs>/surfaces/<name>.picsurf`.

**When to choose it.** For any shape a CAD or meshing program can export. It is the only surface type.

**Parameters it owns.** `path`: a workspace path or a list of them; `picurv inputs import immersed-surface <file>` puts a file in `inputs/surfaces/`. `scale`: the length in metres of one file unit, default 1. STL files carry no units, and CAD programs often write millimetres.

**Interactions.** `transforms` and `fluid_side` apply after it and do not depend on it. `picurv precompute` builds the staged surface as the `immersed-surfaces` asset, rebuilt when a file, `scale`, a transform or `length_ref` changes.

**Diagnostics.** `picurv validate` reads the files, so a missing, unreadable or open surface is reported before a run is staged.

**Evidence.** Implemented, with unit coverage: `tests/test_immersed_bodies.py` covers reading, joining, closing, winding, placing and staging, and `make unit-immersed-boundary` (`tests/c/test_immersed_boundary.c`) the solver's distances, cell types and donors against the shapes' formulas.

**Limitations.** Parts that touch along an edge must be separate bodies. A sheet without thickness has no inside and is refused. Self-intersecting surfaces are not detected.

@section p07_passthrough_sec 8. solver_parameters (Advanced)

Optional escape hatch for flags not yet exposed in structured schema:

```yaml
solver_parameters:
  -mom_stability_shadow: true   # diagnostic-only momentum stability estimate
  -picurv_verify_ghost_updates: true   # test-only: cross-check partial ghost updates and migration newcomers
```

Use sparingly and prefer structured keys when available.

@section p07_modular_sec 9. Mixing With Other Profiles

`case.yml` is designed to be combined with reusable profiles for the other config roles.

Common patterns:

- one `case.yml` + multiple `monitor.yml` files (debug vs production output),
- one `case.yml` + multiple `post.yml` recipes (quick scalar check vs heavy VTK/statistics),
- one `solver.yml` reused across many `case.yml` files,
- one `cluster.yml` reused across many runs and sweeps.

For worked combinations, see **@ref 49_Workflow_Recipes_and_Config_Cookbook**.

@section p07_next_steps_sec 8. Next Steps

Proceed to **@ref 08_Solver_Reference**.

Cross-file contract/mapping:
- **@ref 14_Config_Contract**
- **@ref 15_Config_Ingestion_Map**
- **@ref 48_Grid_Generator_Guide**
- **@ref 49_Workflow_Recipes_and_Config_Cookbook**
- **@ref 32_Analytical_Solutions**
- **@ref 33_Initial_Conditions**
- **@ref 44_Boundary_Conditions_Guide**
- **@ref 45_Particle_Initialization_and_Restart**

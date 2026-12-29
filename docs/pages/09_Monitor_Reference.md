@page 09_Monitor_Reference Configuration Reference: Monitor YAML

@anchor _Monitor_Reference

For the full commented template, see:

@verbinclude master_template/master_monitor.yml

`monitor.yml` controls runtime monitoring, diagnostics, profiling, run I/O
behavior, and scientific Eulerian field statistics.

@tableofcontents

@section p09_solution_monitoring_sec 1. solution_monitoring

Physical-solution convergence uses the existing runtime monitor through this
contract:

```yaml
solution_monitoring:
  convergence:
    enabled: true
    mode: statistical_steady
    statistical_steady:
      window_steps: 100
```

PICurv writes the normalized settings directly into the generated master
`.control` file as the existing `-solution_convergence_*` options. It retains
`<run.runtime_logs>/solution_convergence.csv`, its columns, and its current observable loops.
`enabled: false` disables that writer and its private history allocation. The
default remains enabled `steady_deterministic` monitoring. Convergence is
observed after every completed timestep; there is no user-facing cadence key.

Mode-specific rules:

- `periodic_deterministic` requires
  `periodic_deterministic.period_steps > 0`;
- `statistical_steady` requires `statistical_steady.window_steps > 0`;
- `steady_deterministic` and `transient` take no nested mode block; and
- a nested block for a different mode is rejected.

There is no `observations.run` sidecar and no observation-plan schema/version
at this boundary. `control` remains the single generated C-ingress artifact for
these settings.

Scientific field statistics are configured separately, under `field_statistics`;
see @ref p09_field_statistics_sec. Solution monitoring logs the measures from which
convergence is judged - it never judges or stops a run itself - and field statistics
answer what the converged flow is; they share no state. What each mode logs is at
@ref p08_cap_conv_steady_deterministic and the entries after it.

The removed `case.yml -> models.statistics.time_averaging` and `-averaging`
surface is not compatible input and is not translated into a replacement
workflow.

@section p09_io_sec 2. io

`io` controls output cadence and console sampling. Directory selection is not a
monitor option: every run uses the fixed homes declared by the workspace contract.
Solver state goes under `<run.solver_output>`, checkpoints under `<run.checkpoints>`,
runtime logs under `<run.runtime_logs>`, and restart materializations under
`<run.inputs>/restart`. A `directories` block is rejected as unsupported input.

```yaml
io:
  data_output_frequency: 100
  particle_console_output_frequency: 100
  statistics_console_output_frequency: 100
  particle_log_interval: 10
  write_initial_checkpoint: true
  write_final_checkpoint: true
```

Mappings:
- `data_output_frequency` -> `-tio`
- `particle_console_output_frequency` -> `-particle_console_output_freq`
- `statistics_console_output_frequency` -> `-statistics_console_output_freq`
- `particle_log_interval` -> `-logfreq`
- `write_initial_checkpoint` -> `-write_initial_checkpoint`
- `write_final_checkpoint` -> `-write_final_checkpoint`

Semantics:
- `data_output_frequency` controls committed-checkpoint cadence. Initial and
  final completed states are also checkpointed, including an off-cadence final
  state, unless `write_initial_checkpoint` or `write_final_checkpoint` is `false`.
- `write_initial_checkpoint` (default `true`) covers the run's first state: step 0 of a fresh
  run, or the starting step of a restart (`branch_start`). `write_final_checkpoint` (default
  `true`) covers the last completed step. Turning them off saves those writes, which dominate
  wall time in short large benchmarks (about 140 GB per write at 10^9 particles), at a cost:
  without its final checkpoint a run resumes (`--continue`) or branches from its last cadence
  checkpoint, and without the initial one there is no step-0 state to post-process. A run
  stopped early by a signal or the walltime guard still checkpoints its last good state.
- Every rank writes and reads its own part of each checkpoint field file through MPI-IO; the
  file format is the same as the rank-0 relay's, so either kind of build reads the other's
  checkpoints. PETSc's `-viewer_binary_mpiio false` (via `petsc_passthrough_options`) moves
  the files through rank 0 instead. On Open MPI 4.1 over Lustre, `export OMPI_MCA_io=romio321`
  in the cluster profile's `execution.module_setup` was measured 19% faster on cold reads and
  7-15% faster on writes than the default OMPIO driver, which there has no Lustre support
  (64 ranks, one case, TAMU Grace).
- Checkpoint-internal `eulerian/`, `particles/`, and `statistics/` names are
  fixed and are not user configuration. See @ref p58_checkpoint_sec.
- `statistics_console_output_frequency` controls how often field-statistics window
  snapshots are printed to the main log. It defaults to `data_output_frequency`, and
  `0` disables the snapshot without disabling accumulation. It is reporting only:
  changing it cannot change any accumulated result.
- `particle_console_output_frequency` controls how often particle snapshots are printed to the main log.
- `particle_log_interval` selects the rows of each particle snapshot: the particles whose ID is a
  multiple of it, at most 32 per rank. Successive snapshots therefore show the same particles,
  which is what `summarize` compares between them, and the table stays the same size however
  many particles the run carries. A closing line states how many rows of how many particles
  were shown.
- If `particle_console_output_frequency` is omitted, `picurv` defaults it to `data_output_frequency`.
- If `particle_console_output_frequency` is `0`, periodic particle console snapshots are disabled.

@section p09_field_statistics_sec 3. field_statistics

Accumulates weighted centered moments of Eulerian fields while the solver runs.
Omit the block entirely to accumulate nothing: no storage is allocated and no
statistics output is produced.

```yaml
field_statistics:
  enabled: true
  windows:
    - name: production
      start_time: 50.0
      end_time: 250.0          # optional; open-ended when omitted
      weighting: physical_time # or: sample
      step_cadence: 10         # exactly one of step_cadence / time_cadence
      fields:
        - {field: Ucat, moments: [first, second]}
        - {field: P, moments: [first]}
      covariances:
        - [Ucat, P]
```

Mappings:
- `enabled` -> `-field_statistics_enabled`
- window count -> `-field_statistics_window_count`
- per window `<i>` -> `-field_statistics_window_<i>_name`, `_start_time`,
  `_end_time`, `_weighting`, `_step_cadence` or `_time_cadence`, `_field_count`,
  `_field_<j>_name`, `_field_<j>_moments`, `_covariance_count`, `_covariance_<k>`

`end_time` is omitted from the control file rather than given a sentinel, because
its absence is what makes a window open-ended.

@subsection p09_fs_windows_sub 3.1 Windows

Each window is an independent average. Windows may overlap; each owns its state.
The name identifies a window's saved state across a restart, so it must be unique
within the file and stable across runs.

- `start_time` is when the window begins. The first state at or after it anchors
  the window without being sampled; see @ref p58_bounds_sub.
- `end_time` is optional. A bounded window completes when it passes it and stops
  changing; an open window accumulates until the run ends.
- `weighting` is `sample` (every accepted state counts equally) or
  `physical_time` (a state is weighted by the interval it represents). Use
  `physical_time` whenever the timestep can vary. On a constant timestep the two
  agree exactly.
- Exactly one of `step_cadence` (positive integer) and `time_cadence` (positive
  number) must be set.

@subsection p09_fs_fields_sub 3.2 Fields and covariances

`fields` lists what to accumulate. The first moment is always kept, because every
centered product is measured against it; adding `second` keeps the centered second
moment that Reynolds stresses, RMS, and TKE are derived from.

| Field | Components | Requires |
| --- | --- | --- |
| `Ucat` | 3 | — |
| `P` | 1 | — |
| `CellType` | 1 | — |
| `Phi` | 1 | — |
| `Psi` | 1 | particles |
| `ParticleCount` | 1 | particles |
| `Nu_t` | 1 | a turbulence model |
| `CS` | 1 | LES |

`covariances` lists cross-field co-moments, such as `[Ucat, P]` for a
pressure-velocity flux. A vector's own Reynolds stresses are **not** a covariance;
they come from `moments: [second]` on that field.

@subsection p09_fs_validation_sub 3.3 Validation

`picurv validate` rejects, naming the offending window:

- a duplicate window name;
- `start_time` greater than or equal to `end_time`;
- neither or both of `step_cadence` and `time_cadence`, or a non-positive value;
- `weighting` outside `{sample, physical_time}`;
- an empty `fields` list, a repeated field, or an empty or unknown `moments` entry;
- a field name that is not accumulable, or whose subsystem is inactive for the run;
- a covariance whose members are not both listed in `fields`, that names one field
  twice, that pairs two vector fields, or that is requested twice.

Combining `--restart-from` with enabled statistics is also rejected: a branch may
follow a different trajectory than the samples already collected, so the windows
would silently restart from zero. Use `--continue` to resume in place, or disable
statistics to branch without them.

@subsection p09_fs_reading_sub 3.4 What a run produces

Accumulated state is written into each committed checkpoint under
`statistics/window_<n>/block_<n>/`, and is restored on `--continue`. Nothing is
derived at solve time; @ref 10_Post_Processing_Reference turns saved state into
Reynolds stresses, RMS, TKE, and fluxes.

While the run is live, `io.statistics_console_output_frequency` prints one line
per window with its state, sample count, accumulated weight, represented time,
progress, and mask coverage. @ref 58_Field_Statistics explains the semantics
behind each of those numbers.

@section p09_logging_sec 4. logging

```yaml
logging:
  verbosity: "WARNING"
  enabled_functions: []
  trace_particles: []        # particle IDs, at most 64
```

- `verbosity` maps to environment variable `LOG_LEVEL` via `picurv` launcher. The levels are
  cumulative, each including the ones before it: `ERROR`, `WARNING`, `INFO`, `DEBUG`, `TRACE`,
  `VERBOSE`. A `LOG_LEVEL` the runtime does not recognise warns once and runs at `ERROR`.
- What each level carries. `WARNING`, the production level, adds warnings to errors. `INFO`
  adds run-level and per-step summaries; `DEBUG`, per-call detail within a step, such as
  solver iterations, boundary handlers and migration passes; `TRACE`, which stages run;
  `VERBOSE`, one line per particle or cell per stage.
- `enabled_functions` is serialized into `whitelist.run` only when non-empty.
- If `enabled_functions` is empty, `picurv` omits `whitelist.run` and the C runtime falls back to its default allow-list, which is `main` and `CreateSimulationContext` only.
- Console output is two-tiered by design. **Operator reporting** - the startup banner, progress, graceful-shutdown notices, and the periodic particle and statistics console snapshots - is gated by `verbosity` alone, so a run always reports what it is doing. **Code-level diagnostics** at `INFO` and below are dual-gated on `verbosity` *and* this allow list, so instrumenting one function for debugging does not drag every other function's output along with it. Warnings and errors print from every function whenever `verbosity` admits them, so a production run at `WARNING` sees them all.
- Raising `verbosity` therefore does not surface a function's `INFO`-and-below diagnostics on its own; name the function here as well. See **@ref 11_User_How_To_Guides** section 3.4 for the workflow.
- `trace_particles` (`-picurv_trace_particles`) names up to 64 particle IDs to follow through a
  run. Every stage that handles one of them prints one line for it, on whichever rank holds it
  and at any `verbosity`, prefixed `[trace pid=<id> step=<n> <stage>]`:
  - `seed`, where seeding placed it;
  - `advect`, its old and new position, velocity, diffusivity and its gradient;
  - `locate`, each walk step's cell and six face distances, every boundary event (clamp,
    reflection, wrap, exit, blocked walk, hand-off to another rank), and the outcome: start and
    final cell, steps, reflections, weights and destination rank;
  - `interpolate`, the host and dual cell, the weights, and for each field its result and the
    eight corner values it came from;
  - `mix`, its scalar before and after the IEM update with the cell mean, diffusivity and
    mixing length;
  - `remove` and `restart`, when it leaves the domain, is lost, or is migrated on a restart.

  The same lines print for every particle at `VERBOSE` when the stage's function is
  allow-listed; tracing selects a few particles at any level instead. With `trace_particles`
  empty a stage pays one compare per particle. It needs particles: validation refuses it when
  the case seeds none and no inlet injects any. The banner lists the traced IDs.
- The progress line follows every completed step with the slowest rank's mean wall time per
  step, the time left at that rate, and, with particles, the run's lost-particle count. At
  `WARNING` and above each update is its own line, so a scheduler log keeps the history.
- `solver_monitoring.poisson.pic_true_residual` echoes the Poisson iteration rows to the
  console only at `INFO` or more detail; the Poisson history file gets them at every level.
- An explicitly provided `whitelist.run` must contain at least one function name; an empty whitelist file is invalid.
- `config/monitors/Standard_Output.yml` uses `WARNING` with an empty allow-list for quiet production runs; the startup banner still reports the walltime-guard status.
- Runtime diagnostics CSVs (`search_metrics.csv`, `scatter_metrics.csv`, `interpolation_error.csv`, `les_coefficient.csv`, `wall_model.csv`, `driven_flow.csv`) are in solver units. Each row carries `time` in solver time and a `physical_time` column in seconds (`time * length_ref / velocity_ref`), so a history can be plotted in physical time without the case's scales at hand. `physical_time` is the last column of every one of these files except `search_metrics.csv`, where the exit, reflection and wrap counters follow it, and `wall_model.csv`, where the location of each maximum follows it. See @ref p19_output_sec.
- Some runtime artifacts are independent of console verbosity. For particle-enabled runs, `<run.analysis.metrics>/search_metrics.csv` is written automatically and includes both raw search counters and derived signals such as `search_failure_fraction`, `search_work_index`, and `re_search_fraction`; allow-listing `LOG_SEARCH_METRICS` only affects the optional compact console summary.
- LES runs with `monitor.yml -> diagnostics.les.enabled` (@ref p09_les_diagnostics_sub) write `<run.analysis.metrics>/les_coefficient.csv`, one row per step or per configured cadence. It carries the effective model coefficient reported as `Cs`, its spatial spread, eddy-viscosity levels, the modelled subgrid kinetic energy, and the volume fractions that were backscattering or limited before clipping. Those values are instantaneous volume statistics, not time averages; window-averaged statistics of the same model's fields come from `field_statistics` instead. Column definitions are at @ref p72_diagnostics_sec, and the history is plottable without leaving the CLI: `picurv summarize --run-dir <run> --plot les.cs_effective`.
- Runs with `case.yml -> models.physics.turbulence.wall_function.enabled` write `<run.analysis.metrics>/wall_model.csv`, one row per step, independently of whether LES is active. It carries the friction velocity the selected law produced - mean, RMS, and extrema over the wall-face elements, with the wall face and global `i, j, k` cell at which the maximum friction velocity and the maximum `y+` occur (`u_tau_max_face`, `u_tau_max_i`, ..., `y_plus_max_k`) - together with the first-cell `y+` and wall distance of those elements, and the number of elements. `y_plus_mean` is the column to read first: it says whether the first cell lies where the selected law is valid, and it cannot be recovered afterwards from the velocity field. A step that reaches no wall face writes no row and warns instead, so an empty file means no `WALL` face was reached rather than a wall with nothing happening at it. Statistics are over wall-face elements, so a cell beside two walls contributes one sample per wall. `nu_wall_over_nu_mean` is the other one to read: the eddy viscosity a gradient closure would need across the resolved first cell to carry the stress the model applies, `u_tau^2 y / |U_1| - nu`, as a multiple of the molecular value. The stress itself is applied on the wall face whatever this is; a value far from `y+/u+ - 1` (roughly 13 at `y+ = 267`) means the resolved first-cell velocity disagrees with the law the model evaluated from the second cell. Runtime checks accompany these columns: a wall-face mean `y+` outside the selected law's valid range warns on every sample and stops the run after ten consecutive ones, since that is a property of the mesh and cannot be caught before the grid exists; a maximum above the range is reported once, with its location, without stopping the run. The location columns place a local excursion - `u_tau_max` growing while `u_tau_mean` stays flat - without writing a field; the lowest rank wins a tie. Plottable the same way: `picurv summarize --run-dir <run> --plot wall_model.y_plus_mean`.
- Runs with an `INLET` or `OUTLET` face write `<run.analysis.metrics>/boundary_pressure.csv`, one row per such face per step: the face, its type, its open area, and `mean_pressure`, the pressure in the cells beside the face averaged over their face areas, with `area` and `mean_pressure` in physical units. Pressure carries an arbitrary constant, so the difference between an inlet row and an outlet row at the same step is the quantity to read: the pressure drop that drives an inflow-outflow domain, and the transient that enforces any change in its flow rate. Edge and corner cells are left out, as in the conservation outlet's flux sum. The last five columns record a `conservation` outlet's backflow clip for the step (@ref 44_Boundary_Conditions_Guide): `reversed_faces`, the face elements the uniform flux correction would leave with flux into the domain; `reversed_area_fraction`, their share of the row's open area; `clipped_faces`, the elements zeroed because their copied flux points inward; `clip_active`, 1 when the clip rule wrote the face; and `psi`, the factor the other elements were scaled by. An inlet row, and an outlet step with nothing reversed, records zeros and `psi = 1`. `reversed_faces` above zero on most steps means flow is entering through the outlet. On a multi-block case only the first block's faces are recorded.
- Runs driven by a `constant_flux` or `initial_flux` periodic handler write `<run.analysis.metrics>/driven_flow.csv`, one row per step, in any geometry and under either momentum solver. It carries the target and measured volumetric flux, the cross-section area and the bulk velocity they imply, the controller's correction, and `driving_acceleration` - the momentum source per unit mass along the driven axis that the step actually applied, which is zero on a step whose correction was negligible and nothing was added. In a statistically stationary flow its time average balances the mean wall stress: `u_tau^2 / h` in a channel of half-height `h`, `tau_w P / A` in a duct of wetted perimeter `P` and area `A`. That is the friction velocity a wall-modelled run's own `wall_model.csv` can be checked against, and the `--driven-flow-csv` option of the driven-channel and driven-duct profile tools uses it. Plottable as `picurv summarize --run-dir <run> --plot driven_flow.driving_acceleration`.
- Use **@ref 53_Search_Robustness_Metrics_Reference** for the exact metric definitions and formulas.
- The solver's own per-step records are CSV files in `<run.runtime_logs>` too, in the same
  shape: `Continuity_Metrics.csv` (maximum divergence and its `[k][j][i]` location, Poisson
  source imbalance, boundary fluxes), `solution_convergence.csv`, the momentum histories
  (`Momentum_Solver_DualTime_Picard_Jameson_RK_History_Block_<b>.csv`, or the Newton-Krylov
  `Momentum_Solver_Newton_Krylov_{History,Linear_History,Summary}_Block_<b>.csv`),
  `Poisson_Solver_Convergence_History_Block_<b>.csv` (`true_norm` and `relative_norm` are filled
  only when `pic_true_residual` asks for the true residual, which costs a residual evaluation per
  iteration), `Poisson_Solver_Summary_Block_<b>.csv` (one row per pressure solve: KSP reason,
  iterations, final norm, and whether the projection proceeded), the runtime memory record below, and the final `ProfilingSummary_<Solver|PostProcessor>.csv`.
  Each starts with one header line; `#` lines are comments. `picurv summarize --list-tables`
  names the ones a run has and `--table <name>` prints them as aligned columns.
- Every one of these runtime files carries its column header only once and is opened for
  append, except that a fresh run empties the solver histories and the two profiling records
  (`ProfilingSummary_*.csv` and `Profiling_Timestep_Summary.csv`) at their first write. A run continued in place
  therefore extends the file it already has rather than replacing it, and the seam is marked
  with a `# Continuation from step N` comment on the first row the continuation produces. That
  marker is what lets a reader - and `picurv summarize --plot` - treat the segments either as
  one history or as separate series, instead of inferring a restart from a discontinuity in the
  data. A restart into a *new* run directory starts fresh files, because the log directory is
  new.

Supported verbosity strings:
- `ERROR`
- `WARNING`
- `INFO`
- `DEBUG`
- `TRACE`
- `VERBOSE`

@section p09_startup_banner_sec Startup banner and solver-specific output

The rank-zero `CASE SUMMARY` is an effective-configuration report, rather than
a dump of every possible option. It is printed independently of `logging.verbosity`
so a quiet production profile still records the run identity, I/O cadence,
walltime-guard status, and active state source.

- Particle cadence, row sampling, restart mode, initialization mode, and
  interpolation are shown only when particles are configured.
- Eulerian source details distinguish a fresh initial condition, a restart, and
  `load` authority.
- Turbulence lines report the resolved closure rather than the model name alone: the
  filter width, test filter, dynamic cadence, averaging mode and directions, limiting
  mode and ceiling, viscosity floor, gradient term, and diagnostics state, followed by
  the wall-function model and its roughness height. A setting can therefore be confirmed
  to have landed without re-reading the generated control file.
- `Initial Pseudo-CFL (Courant)` appears only for `Dual Time Picard Jameson RK`.
  It is intentionally absent for `Newton Krylov` and explicit RK, where that
  controller is not active.
- Newton--Krylov iteration detail is controlled by `solver_monitoring.momentum`
  below and its structured solver controls are documented in
  **@ref 08_Solver_Reference** and **@ref 55_Newton_Krylov_Momentum_Solver**.
- The banner also records the effective console log level, profiling mode and
  final-summary setting, runtime-memory-log state, and the selected solution
  convergence mode. Periodic and statistical convergence modes additionally
  show their active period or window; those fields are omitted otherwise.
- `Statistics Console Cadence` is always present. It reports the configured
  cadence, or `DISABLED` distinguishing a silenced console over accumulating
  windows from a run that configured none, so a log is never ambiguous about
  whether statistics were being collected.

The C `unit-io` contract test verifies these conditional banner fields, while
`unit-logging` verifies the logging behavior described on this page. Both are
included in the runtime layer of `make certify-docs`; the GitHub documentation
workflow runs the dependency-free structural documentation checks on every main
push and every third day.

The structural certification also runs a user-facing reporting audit. It rejects
raw C console emissions outside the approved banner/logging/bootstrap/progress
surfaces and verifies that the C banner plus CLI and `picurv summarize` retain
their solver-specific reporting branches. The checked-in
`tests/tooling/user_facing_reporting_contract.json` also declares every CLI
command's parser, handler, and context marker, including submission and plot
paths.

@section p09_profiling_sec 5. profiling

```yaml
profiling:
  timestep_output:
    mode: "selected"
    functions:
      - FlowSolver
      - PoissonSolver_Multigrid
  final_summary:
    enabled: true
  helpers: []                  # or a list of names, or "all"
```

Every profiled PICurv function is a PETSc log event, so these timings, PETSc's own events and
`log_view` (@ref p09_diagnostics_sec) read one record. Functions come in two kinds:

- **Aggregates**, called once or a few times per step or solver pass (`FlowSolver`,
  `LocateAllParticlesInGrid`, `InterpolateAllFieldsToSwarm`, the scatter, migration, ...), are
  always timed.
- **Helpers**, called per particle or per cell (`UnpackSwarmFields`, `CheckCellWithinLocalGrid`,
  `LocateParticleOrFindMigrationTarget`, `MetricJacobian`, ...), are timed only when
  `helpers` names them. While `helpers` names none, a helper costs one flag test per call;
  once it names any, an unnamed helper also costs PETSc's per-event check, and a named one
  about 100 ns per call on an optimized PETSc build, which at about 19 helper calls per
  particle per step adds noticeably to a large particle run. `helpers: all` turns every helper on, for a short
  diagnostic run.

Which functions are aggregates or helpers, how a new function is instrumented, and the
measured per-call costs are in @ref 59_Function_Identity_and_Observability_Specification.

Rules:
- `timestep_output.mode`:
  - `off`: disable per-step profiling output
  - `selected`: write only the listed functions each timestep
  - `all`: write all instrumented functions seen in a timestep
- `timestep_output.functions` is required only when `mode: selected`. Names must be
  instrumented functions - the ones the `mode: all` file and the final summary list, such
  as `FlowSolver`, `MomentumSolver_DualTime_Picard_JamesonRK`, `PoissonSolver_Multigrid` and
  `ComputeRHS`. A name that is not instrumented records nothing; the run warns about it
  after the first step, and a list with no instrumented names writes no file.
- Names the Poisson rewrite changed are translated with a warning, in this list and in
  `logging.enabled_functions`: `PoissonSolver_MG` becomes `PoissonSolver_Multigrid`,
  `Projection` becomes `ProjectVelocity`, `PoissonLHSNew` becomes `AssemblePoissonOperator`,
  and `PoissonRHS` becomes `ComputePoissonRHS`. Names of functions it removed are dropped
  with a warning.
- Per-step rows go to `<run.runtime_logs>/Profiling_Timestep_Summary.csv`; the name is fixed.
- `final_summary.enabled` controls the end-of-run `ProfilingSummary_<Solver|PostProcessor>.csv`
  file, one row per function. For each it gives the total time on the slowest rank and that rank,
  the mean over ranks, the fastest rank and its time (zero on a rank that never called it), the
  calls summed over ranks, the mean time per call, and the fewest and most calls on one rank;
  rows are sorted by the slowest rank within each `section`. Section `picurv` lists the PICurv
  functions that were timed (aggregates, and the helpers `helpers` enabled); section `petsc` lists
  PETSc's own events that ran (`KSPSolve`, `VecScatterBegin`, `DMSwarmMigrate`, ...) the same way.
  PETSc's times are inclusive and run inside PICurv's, so the sections are not added together.
  `picurv summarize --table profiling --columns function,max_time_s,calls` shows it.
  The per-step file reports rank 0 only; a step's values are the change in each event's running
  totals over that step, and an event still open at the step's end (the time loop itself) adds
  its time when it ends.
- `helpers` lists the helper functions to time, by the names the final summary shows when they
  are enabled, or is `all`. Names the Poisson rewrite changed are translated as above.

@section p09_diagnostics_sec 6. diagnostics

Structured diagnostics for PETSc memory/object/function debugging plus a compact
PICurv runtime memory log:

```yaml
diagnostics:
  petsc:
    info:
      enabled: false
      classes: [snes, ksp]
    malloc_debug: false
    malloc_test: false
    malloc_dump: false
    malloc_view: false
    malloc_view_threshold: null
    memory_view: false
    log_view: false
    log_view_memory: false
    log_all: false
    log_trace: false
    objects_dump: false
    options_left: null
  runtime_memory_log:
    enabled: true
```

Rules:
- PETSc initialization-time diagnostics such as `malloc_debug` and `malloc_test`
  are passed on the executable command line, not only through the generated
  `.control` file.
- `info.enabled: true` writes PETSc initialization and runtime detail to
  `<run.runtime_logs>/PETSc_Info_Solver.log.<rank>` (or the matching
  postprocessor files); PETSc appends the emitting MPI rank.
  `info.classes` optionally restricts output to PETSc class names such as `snes`
  and `ksp`; use an empty list for all classes. This maps to PETSc `-info` during
  initialization. See [PetscInfo](https://petsc.org/main/manualpages/Sys/PetscInfo/).
  PETSc opens the file before a fresh run clears its log directory, so the solver
  reopens it once the directory exists again; on a fresh run the records written
  during PETSc initialization itself are therefore not in the file. `make smoke`
  asserts that the solve's `ksp` records are.
- For example, this YAML:

```yaml
diagnostics:
  petsc:
    malloc_debug: true
    log_view: true
    objects_dump: "all"
```

adds PETSc startup arguments like:

```text
-malloc_debug -log_view :runs/<run_id>/logs/PETSc_LogView_Solver.log -objects_dump all
```

for the solver stage, with analogous `PostProcessor` log names for post runs.
- `malloc_view`, `log_view`, and `log_trace` accept `false`, `true`, or a
  non-empty PETSc viewer/path string. When set to `true`, PICurv writes
  run-local defaults such as `<run.runtime_logs>/PETSc_MallocView_Solver.log`,
  `<run.runtime_logs>/PETSc_LogView_Solver.log`, and matching `PostProcessor` files.
- `objects_dump` accepts `false`, `true`, or `all`.
- `options_left` accepts `true`, `false`, or `null`; use `null` to omit the
  PETSc option entirely. The
  postprocessor reads the solver's control file, so for post runs `null` means `false`:
  otherwise every solver-only option would be reported as unused.
- PETSc diagnostics that support output files use run-local defaults under
  `<run.runtime_logs>/`, with solver/postprocessor-specific filenames. Boolean-only PETSc
  diagnostics remain in the captured solver/post stream logs.
- `runtime_memory_log` writes `<run.runtime_logs>/Runtime_Memory.csv` (a fixed name), a rank-reduced record with one row per step: the maximum over
  ranks of the process and PETSc allocation signals, and `step_wall_s`, the slowest rank's
  wall time for that step. Final and shutdown rows carry the reason the run ended.
- `picurv summarize` reports the latest runtime memory signals and the step time, this step's
  and the run's mean, when the record is present.
- `picurv summarize --list-plot-series` exposes available plottable scalar monitor histories,
  and `--plot <qualified-series>` renders full or last-N append-order histories
  through standalone `generators/plot.gen`.

@subsection p09_les_diagnostics_sub 6.1 LES coefficient log

```yaml
diagnostics:
  les:
    enabled: true        # -> -les_diagnostics
    cadence: 1           # -> -les_diagnostics_cadence, steps between rows
    yoshizawa_ci: 0.09   # -> -les_yoshizawa_ci
```

With LES enabled in `case.yml`, this appends one row per `cadence` steps to
`<run.analysis.metrics>/les_coefficient.csv`: the effective coefficient as `Cs`, its spread,
eddy-viscosity levels, the modelled subgrid kinetic energy `k_sgs = 2 C_I Delta^2 |S|^2`, and
the fractions of the domain backscattering or limited before clipping (@ref p72_diagnostics_sec).
`yoshizawa_ci` is the `C_I` of that reported energy only; it never enters the eddy viscosity or
the momentum equations, which is why it lives with the log rather than with the model. The
cadence must be a positive integer and the constant non-negative.

`case.yml -> models.physics.turbulence.les.diagnostics` is the deprecated former location, still
read with a warning; setting both is refused.

@section p09_solver_monitoring_sec 7. solver_monitoring

Human-readable solver monitor controls. PICurv maps these keys to the raw
C/PETSc flags written into the generated `.control` file:

```yaml
solver_monitoring:
  momentum:
    newton_krylov_history: false
    snes_monitor: true
    snes_converged_reason: true
    ksp_monitor: true
    ksp_converged_reason: true
  poisson:
    pic_true_residual: true
    true_residual: false
    converged_reason: true
    view: false
  petsc_passthrough_options:
    -ps_pc_svd_monitor: false
```

Mappings:
- `momentum.newton_krylov_history` -> `-mom_nk_pic_monitor`
- `momentum.snes_monitor` -> `-mom_nk_snes_monitor`
- `momentum.snes_converged_reason` -> `-mom_nk_snes_converged_reason`
- `momentum.ksp_monitor` -> `-mom_nk_ksp_monitor`
- `momentum.ksp_converged_reason` -> `-mom_nk_ksp_converged_reason`
- `poisson.pic_true_residual` -> `-ps_ksp_pic_monitor_true_residual`
- `poisson.true_residual` -> `-ps_ksp_monitor_true_residual`
- `poisson.converged_reason` -> `-ps_ksp_converged_reason`
- `poisson.view` -> `-ps_ksp_view`

Rules:
- The structured `momentum.*` and `poisson.*` keys are booleans. `true` emits
  a bare switch and `false` emits nothing; no Boolean monitor is serialized as
  a numeric viewer argument.
- The `momentum.*` keys apply only when `strategy.momentum_solver` is
  `Newton Krylov`. Under another momentum solver they are not emitted, so one
  `monitor.yml` can serve a Picard and a Newton-Krylov profile of the same case.
- Neither the `momentum.*` nor the `poisson.*` keys are emitted when
  `operation_mode.eulerian_field_source` is `load` or `analytical`: no flow solve runs, so
  there is nothing for them to monitor. Explicit `petsc_passthrough_options` are still passed.
- `momentum.newton_krylov_history` writes PICurv's own rank-zero history files
  rather than enabling a PETSc stdout monitor: one row per Newton iteration and
  one row per Krylov iteration. The per-Krylov row carries the requested
  relative tolerance beside PETSc's reported residual norm, which is what
  distinguishes an Eisenstat-Walker tolerance change from the linear solve
  degrading. It is flushed every iteration.
  [Newton-Krylov guide](55_Newton_Krylov_Momentum_Solver.md) names the files and
  their columns. The Newton summary log is written whether or not this is set.
- `petsc_passthrough_options` remains available for raw PETSc flags not yet
  exposed as structured YAML. In passthrough, `true` emits a switch-only flag,
  `false` omits the flag, and non-boolean values emit `flag value`.
- `solver_monitoring` is written into the generated `.control` file and
  consumed during solver setup, while `diagnostics.petsc` is placed on the
  executable command line for PETSc initialization-time diagnostics.
- Legacy direct flag entries under `solver_monitoring` are still accepted for
  compatibility, but new profiles should prefer the structured form above.

@section p09_next_steps_sec 8. Next Steps

Proceed to **@ref 10_Post_Processing_Reference**.

Also see:
- **@ref 14_Config_Contract**
- **@ref 15_Config_Ingestion_Map**
- **@ref 50_Modular_Selector_Extension_Guide**
- **@ref 58_Field_Statistics**

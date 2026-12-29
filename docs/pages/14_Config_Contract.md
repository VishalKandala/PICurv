@page 14_Config_Contract Configuration Contract (YAML -> Generated Artifacts -> Runtime)

@anchor _Config_Contract

@pagemeta{Reference, Users and contributors, Current behavior}

This page is the user-facing source of truth for the configuration contract implemented by `picurv`.
It describes the launcher-level contract, which may be stricter or more explicit than the raw C defaults because `picurv` validates and normalizes inputs before runtime.

@tableofcontents

@section p14_inputs_sec 1. Required Input Roles

`picurv` composes a standard single-run workflow from five logical inputs, with two additional files for cluster/sweep modes:

1. `case.yml`: physics, grid, BC definitions, run control.
2. `solver.yml`: numerical strategy and solver parameters.
3. `monitor.yml`: I/O, logging/profiling, and diagnostics controls.
4. `post.yml`: post-processing recipe.
5. MPI launch settings (`-n`, executable stage selection).
   - `-n/--num-procs` sizes both solver and field postprocessor launches.
   - optional `--ni/--nj/--nk` give the MPI decomposition (@ref p05_decomposition_ssec).
   - optional site execution defaults can be supplied via nearest `.picurv-execution.yml`.
6. (Cluster mode) `cluster.yml`: <run.scheduler>/resource/launcher contract.
7. (Sweep mode) `study.yml`: parameter matrix + metrics/plot contract.

You can name files however you want. File names are not hardcoded on the C side; `picurv` resolves paths and emits generated artifacts.

These roles are intentionally modular:

- `case.yml` describes physical setup and geometry contract.
- `solver.yml` describes numerical strategy.
- `monitor.yml` describes logging, diagnostics, profiling, and I/O behavior.
- `post.yml` describes post-processing outputs.

In normal use, you reuse and mix these files instead of cloning one monolithic config for every run.

@section p14_artifacts_sec 2. Generated Artifacts

For each run, `picurv` generates:

- `<run_id>.control`: master PETSc/control flags for solver/post setup.
- `bcs.run` or `bcs_block*.run`: boundary condition definitions.
- `whitelist.run`: logging function allow-list.
- `profile.run`: selected per-step profiling function list (only when `profiling.timestep_output.mode: selected`).
- `post.run`: key=value post-processing recipe consumed by C post parser.

@section p14_case_sec 3. Case Contract Highlights

- `grid.mode` supports: `file`, `programmatic_c`, `grid_gen`.
- For `programmatic_c`, per-block arrays are supported for geometry (`im/jm/km`, bounds, stretching).
- `programmatic_c.im/jm/km` are cell counts in YAML; `picurv` converts them to node counts before writing `-im/-jm/-km`.
- `grid.da_processors_x/y/z` (and legacy `grid.programmatic_settings.da_processors_*`) are deprecated:
  read with a warning, below `--ni/--nj/--nk` and `cluster.yml -> execution.decomposition`
  (@ref p05_decomposition_ssec). Per-block MPI decomposition is not supported.
- For `grid_gen`, `grid.generator.config_file` is required today. `grid.gen` consumes cell counts and writes node counts into `.picgrid`.
- `grid.generator.output_file`, `stats_file`, and `vts_file` are rejected: `picurv` chooses the destination for the generated grid, its `.vts` preview, and its `.info` quality report, and writes all three unconditionally into the run's own asset store.
- Generated initial conditions reject `output_file`, `summary_json`, and `spectrum_csv` in `properties.initial_conditions.params`, and generated or `field_slice` inlet profiles reject `source.output_file`, for the same reason.
- `grid.generator.cli_args` is a raw token list passed through to `grid.gen`, but closed-choice values inside it (a `--cross-section` value, or the segment kinds inside `--wall-j-lo`/`--path`/`--transforms`/etc.) are checked at validation time against the same sets `grid.gen` itself enforces, so a misspelled selector fails before the run rather than partway into it. See @ref p48_grammar_ssec.
- `boundary_conditions` is a list of six face entries.
- `INLET` takes `prescribed_velocity`, whose `source` is an expression or data:
  `type: file` or `type: field_slice`, or a `sum` of expressions and at most one of those.
  Old-field slices are produced by Python, written under `<run.inputs>/`,
  summarized in `profile.info`, then staged into the C-side `source_file` contract. An
  expression source and its `bulk_velocity` or `flow_rate` reach C as quoted `-face_source_<id>_*`
  control options. The top-level `constants:` are numbers every source may use, inlined by Python.
- `solver_parameters` is an advanced passthrough map for raw flags not yet modeled in schema.
- `properties.initial_conditions` takes one `source`: expressions, a generator, a file, or a `sum`
  of expressions and at most one of those (@ref p33_source), and optional `constraints`.
- `generator: ic_gen` runs your own script: it requires `params.script`, `params.field` and
  `params.config_file`, and stages its PETSc vector output exactly like a file term; `programmatic_c`
  cases materialize its bridge grid from scalar `programmatic_settings`.
- field-sliced inlet data sources default to `generators/profile.gen`
  and accept optional `source.script`.
- `type: file` requires `field: Ucat|Ucont` and `path`. The payload is physical unless it
  names `source_case`, or `velocity_scale` (and `length_scale` for `Ucont`), for a field an earlier
  run saved in its solver units.
- file-backed ICs currently support single-block cases only.
- `solver.operation_mode.eulerian_field_source` and `run_control.start_step` determine whether
  `initial_conditions` has authority.

@section p14_solver_sec 4. Solver Contract Highlights

- `operation_mode.eulerian_field_source` -> `-euler_field_source`
- `verification.sources.diffusivity` -> `-verification_diffusivity_expr`
- `verification.sources.scalar` -> `-verification_scalar_expr`
- `strategy.momentum_solver` -> `-mom_solver_type` via normalized names.
- `tolerances.max_consecutive_unconverged_steps` -> `-mom_max_unconverged_steps` (default 0,
  never stop; a non-negative integer): stops the run once that many consecutive momentum steps
  are committed unconverged, under either iterative momentum solver.
- Solver-specific block support includes `momentum_solver.dual_time_picard_jameson_rk`
  and `momentum_solver.newton_krylov`.
- Deprecated `dual_time_picard_rk4` and `rk4_residual_noise_allowance_factor`
  spellings are accepted only as compatibility aliases and normalize to Jameson controls.
- `momentum_solver.dual_time_picard_jameson_rk` controls and their C-side flags:
  - `max_pseudo_steps` -> `-mom_max_pseudo_steps` (default 50): maximum accepted pseudo-time
    iterations per physical step; rejected iterations are counted separately.
  - `absolute_tol` -> `-mom_atol` (default 1e-7): **inactive while a residual tolerance is
    set**, which is now the default. Retained only for the legacy update-only branch, where it
    stops when `||ΔU||_∞ < tol`. That branch can converge falsely: `||ΔU||_∞ ≈ dtau·||R||`, so it
    also goes small when `dtau` collapses.
  - `relative_tol` -> `-mom_rtol` (default 1e-4): stagnation guard on
    `||ΔU||_∞ / ||ΔU₀||_∞`, paired with the relative residual test.
  - `residual_absolute_tol` -> `-mom_resid_atol` (default 1e-8): **dimensionless**; converges
    when `||R||_∞ ≤ tol · resid_ref` with `resid_ref = a0·||Ucont||_∞/dt`. Sufficient on its own.
  - `residual_relative_tol` -> `-mom_resid_rtol` (default 1e-3): converges when
    `||R||_∞ / ||R₀||_∞ ≤ tol`, together with `relative_tol`.
  - `jameson_residual_noise_allowance_factor` -> `-mom_dt_jameson_residual_norm_noise_allowance_factor`
    (default 1.1, must be ≥ 1): EMA-smoothed residual ratio threshold above which a
    pseudo-time trial is rejected and the pseudo-CFL is reduced. Raise toward 1.2–1.5 for
    convection-dominated or non-monotone convergence histories; lower toward 1.05 for strict
    monotone enforcement.
  - `ratio_ema_alpha` -> `-mom_ratio_ema_alpha` (default 0.3, range [0, 1]): exponential
    moving-average coefficient applied to the step-to-step residual ratio before the rejection
    decision. `smoothed = α × raw + (1−α) × prev`. Setting `α = 1.0` recovers the original
    raw-ratio behavior; `α = 0.3` requires ~3–4 consecutive bad trials to trigger rejection.
    The smoothed value is committed only when its trial is accepted: a rejected trial is rolled
    back and its ratio does not carry into the next decision. See @ref p24_convergence_sec.
  - `pseudo_cfl.*` values are dimensionless Courant numbers (Phase 3+). The solver computes the
    pseudo-time step as `dtau = pseudo_cfl / lambda_max`, where `lambda_max` is the global maximum
    convective spectral radius of the current velocity field. This makes `pseudo_cfl` independent
    of the physical timestep `dt`, grid size, and flow speed. Stable range for the 4-stage Jameson
    RK smoother is ~0–2.83.
  - `pseudo_cfl.initial` -> `-pseudo_cfl` (default 0.5): starting pseudo-CFL (Courant number).
  - `pseudo_cfl.minimum` -> `-min_pseudo_cfl` (default 0.001): floor below which no further
    CFL reduction is attempted; the solver breaks the retry loop at this point.
  - `pseudo_cfl.maximum` -> `-max_pseudo_cfl` (default 2.0): ceiling on CFL growth (stability limit ~2.83).
  - `pseudo_cfl.growth_factor` -> `-pseudo_cfl_growth_factor` (default 1.1, must be ≥ 1):
    factor applied to the pseudo-CFL after a well-converging accepted trial. Set to 1.0 to
    disable CFL growth entirely.
  - `pseudo_cfl.reduction_factor` -> `-pseudo_cfl_reduction_factor` (default 0.75, must be
    in (0,1)): factor applied to the pseudo-CFL after a rejected trial.
- `momentum_solver.newton_krylov.nonlinear_solver.*` -> prefixed `-mom_nk_snes_*`
  options, including `line_search.type` -> `-mom_nk_snes_linesearch_type` and
  the complete `eisenstat_walker.*` block -> PETSc's `-mom_nk_snes_ksp_ew*`
  option set.
- `momentum_solver.newton_krylov.jacobian.*` and `.preconditioner.*` ->
  application-owned `-mom_nk_jacobian_*` and `-mom_nk_preconditioner_*`
  mathematical selectors.
- `momentum_solver.newton_krylov.linear_solver.*` -> prefixed `-mom_nk_ksp_*`
  options; GMRES restart is GMRES-family-only. The PETSc PC backend is derived
  internally and is not a normal structured YAML choice.
- `interpolation.method` -> `-interpolation_method`. Defaults to `Trilinear` (direct cell-center, second-order). Set to `CornerAveraged` for the legacy two-stage path, or `FaceFlux` for a divergence-free particle velocity built from the face fluxes.
- `petsc_passthrough_options` remains the escape hatch for advanced PETSc/C flags.
- `scalar_transport` is the deprecated location of the Schmidt numbers and the IEM
  constant, still read with a warning; set them in `case.yml` (@ref p07_scalar_transport_sec)
  and do not use passthrough for them.
- `case.yml -> models.physics.turbulence` is the structured turbulence control surface.
  LES uses `les.enabled/model` plus `constant_cs` -> `-les_constant_cs`,
  `dynamic_frequency` -> `-les_dynamic_frequency`, `filter_width` ->
  `-les_filter_width`, the `test_filter` block (`kernel`, `width_ratio`), the
  `averaging` block (`mode`, `directions`), the `clipping` block (`mode`, `max_cs`,
  `min_viscosity_ratio`), `gradient_model.enabled` -> `-les_gradient_model`, and the
  `diagnostics` block (`enabled`, `cadence`, `yoshizawa_ci`). Wall functions use
  `wall_function.enabled/model/roughness_height`. Legacy `les: true` remains constant
  Smagorinsky (`-les 1`), while `les: 2` selects dynamic Smagorinsky.

  The dynamic-procedure blocks are rejected under `model: constant_smagorinsky` rather
  than silently ignored, and `test_filter.kernel: simpson_ik` is rejected unless the
  case declares both xi and zeta `PERIODIC`, since that stencil assumes they are
  homogeneous.

@note The four LES models, all four filter widths and both test-filter kernels are
supported. Evidence and limits per value are at
@ref p07_les_sec.

Analytical-mode compatibility rule:

- when `operation_mode.eulerian_field_source: analytical` is selected, the field is the case's `properties.initial_conditions.source` (@ref p32_activation_sec).

Verification-pathway rule:

- `solver.yml -> verification.sources.diffusivity` and `solver.yml -> verification.sources.scalar` are reserved for verification-only source overrides when no cleaner end-to-end path exists.
- they are only valid for analytical solver runs.
- `verification.sources.scalar` prescribes particle `Psi` and drives the runtime diagnostic `<run.analysis.metrics>/scatter_metrics.csv` while leaving ordinary production runs unchanged when absent.
- new verification source overrides belong in `verification_sources.*`, with production call sites kept as thin delegation points.

@section p14_monitor_sec 5. Monitor Contract Highlights

- `io.data_output_frequency` -> `-tio`
- `io.particle_console_output_frequency` -> `-particle_console_output_freq` (defaults to `data_output_frequency` when omitted)
- `io.particle_log_interval` -> `-logfreq`
- `logging.trace_particles` -> `-picurv_trace_particles` (comma-separated, sorted distinct IDs)
- run-owned output, restart materialization, logs, and analysis paths are fixed by
  the workspace contract; `io.directories` is rejected
- checkpoint-internal directory and payload names are fixed; monitor YAML does
  not expose Eulerian or particle checkpoint subdirectory overrides
- `profiling.timestep_output` -> `profile.run` when `mode: selected`, plus profiling control flags
- `profiling.helpers` -> `-profiling_helpers <name,name,...>` or `-profiling_helpers all`
- `diagnostics.petsc` -> PETSc startup arguments on solver/postprocessor commands,
  including run-local `-info` output and optional PETSc class filtering
- `diagnostics.runtime_memory_log` -> `-runtime_memory_log_enabled`
- `solution_monitoring.convergence.*` maps directly into the generated master
  control as the existing `-solution_convergence_*` options and retains the
  existing log writer. `enabled` is explicit; sampling occurs every completed
  timestep and has no exposed cadence option.
- `control` remains the single generated C-ingress artifact for physical
  solution monitoring; there is no observation-plan sidecar.
- `field_statistics.enabled` -> `-field_statistics_enabled`, and each window is
  serialized under the `-field_statistics_window_<i>_*` family: name, start time,
  optional end time, weighting, exactly one cadence, and its resolved field and
  covariance entries. An omitted `end_time` is absent from the control file rather
  than given a sentinel, because absence is what makes a window open-ended.
- `io.statistics_console_output_frequency` -> `-statistics_console_output_freq`.
- `io.write_initial_checkpoint` / `io.write_final_checkpoint` -> `-write_initial_checkpoint` / `-write_final_checkpoint`.
  It governs reporting only and is excluded from the window identity hash, so
  changing it cannot change an accumulated result.
- window definitions are resolved and hashed in C, and the post-processor reads
  the same generated control file, so a derived-statistics recipe names windows
  rather than redescribing them.
- the old `case.models.statistics.time_averaging`, `-averaging`, and
  `solver.solution_convergence` ingress locations are rejected rather than
  translated.
- `solver_monitoring.poisson.*` maps readable monitor keys into prefixed Poisson KSP flags.
- `solver_monitoring.momentum.*` maps readable Newton history/SNES/KSP monitor
  booleans into bare `-mom_nk_*` switches.
- `solver_monitoring.petsc_passthrough_options` maps raw PETSc flags directly into control output.

@section p14_post_sec 6. Post Contract Highlights

- Pipelines are serialized into semicolon-delimited C pipeline strings.
- `io.eulerian_fields` -> `output_fields_instantaneous`
- `io.particle_fields` -> `particle_fields_instantaneous`
- `io.input_extensions.eulerian/particle` -> `eulerianExt/particleExt` for post input readers
- `source_data.directory` -> `source_directory`
- `run_control.step_interval` must be positive. When the requested window selects
  multiple checkpoints, it must also be a multiple of `monitor.io.data_output_frequency`.
  For one checkpoint, set `start_step = end_step` and use `step_interval: 1`. The two files are validated together because
  neither can rule the combination out alone: the monitor decides which steps exist
  and the post recipe decides which are asked for.
- `field_statistics.windows/outputs/formats/source_step` ->
  `field_statistics_windows`, `field_statistics_outputs`,
  `field_statistics_formats`, `field_statistics_source_step`. This is a distinct
  contract from `statistics_pipeline`, which reduces particle trajectories.
- `spectra.tasks[*]` is consumed by the conductor rather than by the C
  post-processor: it becomes `generators/spectra.gen` invocations against the
  committed checkpoints. Only a digest, `spectra_signature`, reaches `post.run`, and
  the post-processor accepts and ignores it; it exists so a changed spectra recipe
  reaches the recipe fingerprint that `--continue` compares.
- Each spectra task declares preconditions that are checked against `case.yml` before
  any field is read. `shell_spectrum` requires every face `PERIODIC`, a single block,
  and a uniform axis-aligned Cartesian grid, because a shell-averaged spectrum is only
  defined for a triply periodic homogeneous box. Validation therefore needs both files
  together, and a recipe validated without a case checks only its own internal
  consistency.

@section p14_cluster_sec 7. Cluster Contract Highlights (cluster.yml)

- `scheduler.type` currently supports `slurm` only.
- `resources.account/nodes/ntasks_per_node/mem/time` are required.
- `resources.partition` is optional.
- `resources.scratch_quota` (a size such as `5T`) is optional. Staging warns when the disk use it projects for the run or sweep exceeds it; the value never reaches Slurm (@ref p36_notes_sec).
- `notifications.mail_user/mail_type` are optional; email is validated when provided.
- `execution.module_setup` injects shell lines before launch.
- `execution.launcher` controls launch style (`srun`, `mpirun`, custom). A multi-word launcher string is accepted for site compatibility, but keeping the executable here and extra flags in `execution.launcher_args` is the preferred portable form.
- `execution.launcher_args` provides site-specific launch flags and is appended after any inline tokens parsed from `execution.launcher`.
- when `execution.launcher` / `execution.launcher_args` are omitted, `picurv` falls back to nearest `.picurv-execution.yml` (`cluster_execution`, then `default_execution`) before using the built-in default `srun`.
- `execution.decomposition: {i, j, k}` optionally sets the MPI decomposition of the solver and postprocessor stages; the product must be `nodes * ntasks_per_node`. When omitted, `picurv` chooses one (@ref p05_decomposition_ssec).
- `execution.walltime_guard` optionally tunes the automatic runtime walltime estimator for generated Slurm solver jobs. When omitted, generated solver jobs still use the built-in default policy (`enabled: true`, `warmup_steps: 10`, `multiplier: 2.0`, `min_seconds: 60`, `estimator_alpha: 0.35`). The solver adds 1.5 times the job's last measured checkpoint-bundle write to the headroom these keys set; that reserve has no key (@ref p36_notes_sec).
- `execution.sbatch_passthrough` is a mapping of scheduler-specific flags passed to `#SBATCH`: `key: value` writes `--key=value`, `key: true` writes the bare `--key`, and `false` or `null` writes nothing.
- `cluster.yml` does not currently define run naming. `picurv` derives `run_id` from `<case_basename>_<timestamp>` and uses that same run ID to name generated scheduler jobs.

Optional shared runtime execution file:

- `picurv init` writes `.picurv-execution.yml` into each new case with inert defaults.
- nearest `.picurv-execution.yml` may define:
  - `default_execution`
  - `local_execution`
  - `cluster_execution`
- local precedence is: `PICURV_MPI_LAUNCHER` -> `MPI_LAUNCHER` -> `.picurv-execution.yml` -> legacy `.picurv-local.yml` -> default `mpiexec`
- cluster precedence is: `cluster.yml.execution` -> `.picurv-execution.yml cluster_execution` -> `.picurv-execution.yml default_execution` -> default `srun`

`picurv run --cluster ...` generates:
- `<run.scheduler>/solver.sbatch`
- `<run.scheduler>/post.sbatch`
- `<run.scheduler>/solver_<jobid>.out/.err` and `post_<jobid>.out/.err` after submission
- `<run.scheduler>/submission.json`

@section p14_study_sec 8. Study Contract Highlights (study.yml)

- `base_configs` provides case/solver/monitor/post template paths.
- `study_type` is one of:
  - `grid_independence`
  - `timestep_independence`
  - `sensitivity`
- `parameters` defines cartesian-product sweeps using keys of form:
  - `case.<yaml.path>`
  - `solver.<yaml.path>`
  - `monitor.<yaml.path>`
  - `post.<yaml.path>`
- `metrics` defines CSV/log extractors for aggregate tables.
- `plotting` controls whether plots are generated and output format.
- `execution.max_concurrent_array_tasks` maps to Slurm array throttling `%N`.

`picurv sweep --study ... --cluster ...` generates:
- `studies/<study_id>/scheduler/case_index.tsv`
- `studies/<study_id>/scheduler/solver_array.sbatch`
- `studies/<study_id>/scheduler/post_array.sbatch`
- `studies/<study_id>/scheduler/solver_<array_jobid>_<taskid>.out/.err` and `post_<array_jobid>_<taskid>.out/.err` after submission
- `studies/<study_id>/output/analysis/metrics_table.csv`
- `studies/<study_id>/output/analysis/plots/*`

@section p14_passthrough_sec 9. Escape Hatches and Defaults

- Escape hatches stay supported:
  - `case.solver_parameters`
  - `solver.petsc_passthrough_options`
  - `monitor.solver_monitoring.petsc_passthrough_options`
- Prefer structured keys first: use `solver.momentum_solver.newton_krylov` for
  ordinary Newton SNES/KSP setup, `solver.poisson_solver` for pressure-solver
  KSP/MG setup, and `monitor.diagnostics.petsc` for PETSc startup diagnostics.
- In both solver and monitor PETSc passthrough maps, Boolean `true` emits a bare
  switch, Boolean `false` emits nothing, and other values emit `flag value`.
- Default post input/output extension is `dat` unless overridden.

Launcher defaults vs C defaults:

- some omitted keys intentionally preserve C defaults,
- some omitted keys are now rejected because the launcher requires explicit selection,
- some omissions produce warnings because the launcher knows the downstream C fallback is important.

Examples:

- omitting `properties.initial_conditions.source` is rejected at the launcher level,
- a retired key such as `mode` or `generator` directly under `initial_conditions` is refused, naming its replacement,
- omitting `models.physics.particles.restart_mode` on a particle restart emits a warning that C will default to `load`.

For worked examples and profile-composition patterns, see **@ref 49_Workflow_Recipes_and_Config_Cookbook**.
For selector-specific contributor hook points, see **@ref 50_Modular_Selector_Extension_Guide**.

@page 55_Newton_Krylov_Momentum_Solver Newton--Krylov Momentum Solver

@anchor _Newton_Krylov_Momentum_Solver

This page documents PICurv's matrix-free Newton--Krylov momentum solver: what it
solves, how it is configured, how to read its convergence output, and the
residual-purity invariant that makes it work. It is one of two momentum-solution
approaches in PICurv; see @ref 31_Momentum_Solvers for how it compares to the
dual-time Picard--Jameson solver and how to select between them.

@tableofcontents

@section p55_scope_sec 1. Purpose and Current Scope

The Newton--Krylov solver advances the implicit momentum update by solving the
nonlinear momentum residual directly with PETSc's `SNES`, using a matrix-free
(Jacobian-free) Krylov linearization. It is implemented in
@ref MomentumSolver_NewtonKrylov (`src/momentum_newton_krylov.c`) and is selected
with `strategy.momentum_solver: "Newton Krylov"`.

Version one is deliberately narrow and validates its inputs up front
(@ref MomentumSolver_NewtonKrylov rejects anything outside this set):

- fresh starts and Eulerian field restarts (including `--continue`); the first
  solved restart step uses BDF1 because only the checkpoint state is available;
- immersed bodies are permitted (@ref p07_bodies_sec): a face of a cell next to a body is held at the
  flux the boundary pass sets there, and a face between solid cells at zero;
- boundary handlers limited to no-slip and free-slip walls, the `prescribed_velocity` inlet,
  the conservation outlet, and periodic faces (with paired periodic axes) using
  the `geometric`, `constant_flux`, or `initial_flux` handler.

`2D` (`-TwoD 1`) needs no constraint of its own: `ComputeRHS()` zeroes the i
component's spatial terms, so that row of the residual is the time derivative alone,
whose solution holds a time-constant i velocity exactly, as the Picard solver's skipped
row does. The point-block preconditioner gives the row the same diagonal and nothing
else. `make smoke` compares the two solvers on a planar 2D channel, laminar and LES, and
`nk-2d-mode-mixing-layer-2026-10-22` through the roll-up of the `temporal_mixing_layer`
example on 16 ranks: all 100 steps converged in 2 to 3 Newton iterations, and the vorticity
thickness matched Picard to 3.1e-7 relative while it doubled.

@note The gradient (Clark) model and wall functions both reach this solver through the
shared residual it already evaluates. Two properties are worth knowing before using
them. The preconditioner deliberately does not model the Clark stress, so Krylov counts
can rise with it enabled. That omission is a design choice rather than a gap: the Clark
term is a higher-order gradient contribution, small in magnitude next to the eddy-viscosity
term the diagonal already carries, and unlike that term it is not diagonally dominant - it
couples a cell to its neighbours through a velocity-gradient product, which a point-block
matrix cannot represent without ceasing to be a point block. Including it would cost
assembly and a denser preconditioner for a term whose effect on the diagonal is second
order. Whether that trade is right for a given grid is a measurement nobody has taken; the
Krylov count with and without `gradient_model.enabled` is what would settle it. Wall functions obtain the friction velocity from an iterative
root-find, and a matrix-free Jacobian action amplifies that solve's tolerance by `1/h`,
so a loose inner tolerance shows up as a degraded Jacobian action rather than as an
error.

Within that scope it is a drop-in alternative to the dual-time Picard--Jameson
solver and shares the same fractional-step projection, BDF time discretization,
boundary system, and pressure solve.

@subsection p55_driven_ssec 1.1 Driven periodic faces

The two driven periodic handlers are inside the validated scope. What makes them
admissible is that their momentum source is **frozen for the whole timestep**.
That takes two independent gates, both keyed on `simCtx->step`, because two
pieces of state sit between the flux measurement and the applied force:

1. `bulkVelocityCorrection`, computed in the handler's `PreStep` from the field
   at the start of the step (`src/BC_Handlers.c`);
2. the 50/50 exponential moving average that smooths the force against the
   previous step, held in `SimCtx` and applied in
   `ComputeDrivenChannelFlowSource()` (`src/BodyForces.c`).

Both functions run once per residual evaluation, so gating only the first still
leaves the applied force walking toward its target across evaluations. With both
gated, every residual evaluation in the Newton solve sees the same body force.

This is worth stating explicitly because it is not automatic.
@ref ApplyBoundaryConditions runs the handler `PreStep` sweep once per boundary pass
(up to three per call), and the residual callback calls it on **every** evaluation - so a handler
that recomputed its source in `PreStep` would let that source drift with the
trial vector, silently changing the operator the Newton solve is converging on
and invalidating the finite-difference Jacobian action. The per-timestep freeze
in `PreStep_PeriodicDrivenConstant` is what prevents that. The boundary trim
(`boundaryVelocityCorrection`) is deliberately *not* frozen, but it acts on
boundary fluxes rather than on the momentum source; see @ref p54_driven_cadence_sub.

Because the source is frozen at the start of a step, the flux controller lags the
target by one step - first order in `dt`. Halving `dt` halves the lag. That is the
same lag the Picard solver sees, so results from the two solvers are comparable.

The paired-face checks below still apply: both faces of the driven axis must be
`PERIODIC` and must carry the same handler.

@section p55_equation_sec 2. What Is Being Solved

Each physical timestep advances the contravariant velocity `Ucont` by solving the
discrete momentum residual to zero:

\f[
F(\mathbf{U}) \;=\; -\,\mathrm{RHS}_{\text{spatial}}(\mathbf{U})
\;+\; \frac{a_0}{\Delta t}\,\mathbf{U}
\;-\; (\text{BDF history terms}) \;=\; 0,
\f]

where `RHS_spatial` is the convective + viscous + source assembly (@ref ComputeRHS)
and the time term is the BDF discretization added by @ref ComputeTotalResidual —

- **BDF1** (first physical step): \f$(\mathbf{U}^{n} - \mathbf{U}^{n-1})/\Delta t\f$, \f$a_0 = 1\f$;
- **BDF2** (subsequent steps): \f$(1.5\,\mathbf{U}^{n} - 2\,\mathbf{U}^{n-1} + 0.5\,\mathbf{U}^{n-2})/\Delta t\f$, \f$a_0 = 1.5\f$.

Order selection is centralized in `MomentumUsesBDF2()`/`MomentumBDFCoefficient()`,
shared with the momentum stability estimate. The Newton solver does **not** change
the residual arithmetic, BDF coefficients, conservation-outlet formulas, or the
number of boundary passes; it only changes how the resulting nonlinear system is
solved.

@section p55_snes_sec 3. Residual, Jacobian, Preconditioning Matrix, and PC

The four layers have distinct roles. \f$F(U)=0\f$ is the unchanged nonlinear
equation. The Jacobian operator approximates \f$dF/dU\f$ and is the operator GMRES
uses for the Newton correction. The preconditioning matrix is a cheaper
mathematical approximation to that operator. Finally, the PETSc `PC` is an
internal algorithm that approximately applies the inverse of the supplied
preconditioning matrix.

The solver builds a per-step `SNES` (@ref MomentumSolver_NewtonKrylov):

- **`SNESNEWTONLS`** with a backtracking (`bt`) line search;
- a **matrix-free Jacobian operator** from `MatCreateSNESMF`, whose action is the
  finite-difference directional derivative
  \f$J\mathbf{v} \approx [F(\mathbf{X}+h\mathbf{v}) - F(\mathbf{X})]/h\f$
  (`MatMFFDComputeJacobian`); this is always authoritative;
- by default the preconditioning-matrix argument aliases the Jacobian operator
  and the inner **`KSPGMRES`** uses `PCNONE`;
- optionally, a separately assembled AIJ preconditioning matrix contains the
  frozen-momentum point blocks; its validated internal PETSc backend is
  `PCPBJACOBI`.

Because the Jacobian action is a finite difference of the residual, the residual
**must be a deterministic function of the trial vector** `X` (see
@ref p55_seed_sec). GMRES uses PETSc's default classical Gram--Schmidt
orthogonalization; modified Gram--Schmidt is **not** required and is not enabled.

The Newton loop is: evaluate `F(X)` → form Krylov solve of `J dX = -F` → line
search along `dX` → repeat until an `SNES` convergence test fires. On convergence
the solution is committed into `Ucont`. When `SNES` fails, the residual is recomputed at
the iterate it holds. That iterate is still committed if it meets the dual-time
solver's dimensionless test (step converged), or if its `|R|_2` is finite and no
larger than at entry (step not converged, `simCtx->mom_last_converged` false, run
continues with a warning). Otherwise the entry state is restored (rollback) and the
solve returns `PETSC_ERR_CONV_FAILED`, which stops the run. This is the policy shared
with the dual-time solver; see @ref p31_nonconvergence_sec.

@section p55_residual_sec 4. Residual Evaluation and Boundary Application

One residual evaluation (@ref MomentumNewtonKrylov_FormResidual) performs, in order:

1. copy the trial `X` into the global `Ucont`;
2. synchronize periodic staggered `Ucont` and refresh local `lUcont` ghosts;
3. **deterministic Cartesian seed** (Section 5): reconstruct `Ucat` from the
   current `lUcont`, finalize periodic `Ucat`, and refresh `lUcat` ghosts;
4. @ref ApplyBoundaryConditions — its internal boundary passes (inlet/farfield/
   wall/conservation-outlet handlers, then Cartesian reconstruction,
   dummy/periodic/corner updates): three when a face needs them, one otherwise
   (@ref p44_c_pipeline_sec). Note that this
   includes each handler's `PreStep`, so a handler carrying per-timestep
   controller state must guard it against being advanced here; see
   @ref p55_driven_ssec;
5. @ref ComputeTotalResidual — spatial RHS + BDF time terms + residual boundary
   enforcement;
6. `F = -Rhs`, then a **constrained-row** pass that replaces every
   non-independent row (fixed boundary-normal, homogeneous dummy/tangential, and
   periodic-duplicate rows) with an explicit algebraic equation so the matrix-free
   operator has no zero Jacobian rows.

The three internal boundary passes are unchanged and remain necessary: each pass
refreshes the Cartesian state after a boundary correction so the next pass sees a
consistent field.

@section p55_seed_sec 5. Deterministic Cartesian Seeding (Why It Is Required)

This is the invariant that makes the matrix-free solve correct, and it is easy to
break by "simplifying" the residual, so it is documented explicitly.

**Every evaluation of `F(X)` must start from velocity fields derived from that same
`X`.** The conservation-outlet handler reads the cell-centered Cartesian velocity
`lUcat` during its **first** boundary sweep (it measures the uncorrected outlet
flux and builds the outlet profile from it). If `lUcat` were left over from a
previous residual or matrix-free evaluation, `F(X)` would depend on that hidden
state — two evaluations at the same `X` could differ, and the finite-difference
Jacobian action would be inconsistent.

The velocity-state relationship is:

```
Ucont  : global staggered contravariant flux  (the SNES unknown, = X)
lUcont : local ghosted copy of Ucont
Ucat   : global cell-centered Cartesian velocity, reconstructed from lUcont
lUcat  : local ghosted copy of Ucat  (read by the conservation outlet)
```

So the residual seeds them in exactly this dependency order **before** the first
boundary pass:

```
X / Ucont
  -> synchronize periodic staggered Ucont, refresh lUcont
  -> Contra2Cart:                 reconstruct global Ucat from lUcont
  -> SynchronizePeriodicCellFields("Ucat"):  finalize periodic Ucat planes
  -> UpdateLocalGhosts("Ucat"):   refresh lUcat ghosts (outlet reads lUcat)
  -> ApplyBoundaryConditions (one or three internal passes)
```

Important subtleties, all captured in the source comment above the seed:

- `Contra2Cart()` alone is **not** sufficient: it rebuilds the interior of the
  global `Ucat` but does not refresh `lUcat` (nor `lUcont`), and the outlet reads
  the local ghosted `lUcat`.
- The reconstruction that already happens **inside** `ApplyBoundaryConditions()`
  runs *after* each handler sweep, so it prepares any later pass — it cannot
  prepare the very first outlet read of pass one.
- `SynchronizePeriodicCellFields("Ucat")` must run before the ghost scatter so
  periodic duplicate planes are finalized consistently (it is a no-op when no
  direction is periodic).

Removing or shortening this sequence reintroduces a history-dependent residual and
invalidates the Newton directions. A permanent regression guards it (Section 10).

@section p55_config_sec 6. Configuration

Select the solver and (optionally) tune its PETSc controls. Omitted fields keep
the defaults established in `src/momentum_newton_krylov.c` and PETSc.

```yaml
strategy:
  momentum_solver: "Newton Krylov"   # -> -mom_solver_type newton_krylov

momentum_solver:
  newton_krylov:
    jacobian:
      type: "finite_difference"
      finite_difference:
        mode: "matrix_free"
    preconditioner:
      model: "none"
    nonlinear_solver:
      method: "newtonls"             # -> -mom_nk_snes_type
      absolute_tolerance: 1.0e-10    # -> -mom_nk_snes_atol
      relative_tolerance: 1.0e-8     # -> -mom_nk_snes_rtol
      step_tolerance: 1.0e-12        # -> -mom_nk_snes_stol
      max_iterations: 25             # -> -mom_nk_snes_max_it
      line_search:
        type: "bt"                   # -> -mom_nk_snes_linesearch_type
    linear_solver:
      method: "gmres"                # -> -mom_nk_ksp_type
      absolute_tolerance: 1.0e-10    # -> -mom_nk_ksp_atol
      relative_tolerance: 1.0e-6     # -> -mom_nk_ksp_rtol
      max_iterations: 400            # -> -mom_nk_ksp_max_it
      gmres:
        restart: 80                  # -> -mom_nk_ksp_gmres_restart
```

The point-block alternative replaces the `preconditioner` block with:

```yaml
    preconditioner:
      model: "frozen_momentum_jacobian"
      structure:
        type: "point_block"
```

`jacobian.type: finite_difference` means that the complete deterministic
nonlinear residual \f$F(U)\f$ is differentiated numerically.
`jacobian.finite_difference.mode: matrix_free` means PETSc evaluates directional
products on demand and does not assemble the Jacobian. Finite difference is the
construction type; matrix free is one mode within that type.

No other finite-difference mode or Jacobian type is implemented; any other value is
rejected at validation.

The Jacobian fields map to `-mom_nk_jacobian_type finite_difference` and
`-mom_nk_jacobian_fd_mode matrix_free`. The preconditioner fields map to
application-owned `-mom_nk_preconditioner_*` selectors. They do not emit a
user-selected PETSc PC type. The released
`linear_solver.preconditioner.type: none` spelling is accepted as a deprecated
compatibility alias; it conflicts with a non-none new model. Field-by-field
mappings and validation rules (nonnegative tolerances and positive iteration/restart counts) are the authoritative
configuration reference in @ref 08_Solver_Reference "Solver Reference", section 4.
The complete annotated template is `examples/master_template/master_solver.yml`.

Three configuration layers interact, in increasing precedence:

1. **User-facing YAML** (`momentum_solver.newton_krylov.*`) — the supported surface.
2. **C/PETSc defaults** — used for any field you omit.
3. **`petsc_passthrough_options`** — raw PETSc options applied last. A raw PC
   type must match the backend derived by the preconditioning engine or setup
   fails with an explicit incompatibility error.

The tolerances above are a reasonable starting point. Interpretation:

- `nonlinear_solver.absolute_tolerance` stops Newton when the nonlinear residual
  norm falls below it — the primary physical convergence gate.
- `nonlinear_solver.relative_tolerance` stops Newton relative to the initial
  residual norm.
- `linear_solver.relative_tolerance` controls how tightly each inner GMRES solve
  is converged; a loose `1e-6` inexact-Newton setting is typical and cheap.

Use `nonlinear_solver.eisenstat_walker.enabled` to select fixed KSP tolerances or PETSc inexact-Newton forcing. The block exposes PETSc versions 1--4 and every EW parameter:
initial and maximum relative tolerance, gamma, exponent, safeguard exponent, and
safeguard threshold. PETSc may change the effective KSP tolerance at every Newton
iteration. See [SNESKSPSetUseEW](https://petsc.org/main/manualpages/SNES/SNESKSPSetUseEW/)
and the [SNES manual](https://petsc.org/main/manual/snes/). Other PETSc SNES/KSP
options remain accessible through prefixed `petsc_passthrough_options`.

@section p55_monitors_sec 7. Monitors and Log Output

Newton--Krylov monitors are enabled under `solver_monitoring.momentum` (see
@ref 09_Monitor_Reference):

- `newton_krylov_history` -> `-mom_nk_pic_monitor`: PICurv's own nonlinear and
  inner-linear iteration histories;
- `snes_monitor` -> `-mom_nk_snes_monitor`, `snes_converged_reason` ->
  `-mom_nk_snes_converged_reason`;
- `ksp_monitor` -> `-mom_nk_ksp_monitor`, `ksp_converged_reason` ->
  `-mom_nk_ksp_converged_reason`.

Independently of PETSc monitors, the solver writes structured rank-zero logs into
`log_dir`:

- `Momentum_Solver_Newton_Krylov_History_Block_<b>.csv`: one row per Newton
  iteration (`step,block,newton,nonlinear_norm`);
- `Momentum_Solver_Newton_Krylov_Linear_History_Block_<b>.csv`: one row per KSP
  iteration (`step,block,newton,krylov,requested_rtol,reported_residual_norm`),
  including the effective tolerance after any EW update;
- `Momentum_Solver_Newton_Krylov_Summary_Block_<b>.csv`: one row per physical step
  (`step,block,solver,jacobian,preconditioner,reason,reason_code,newton,evals,krylov,initial_norm,final_norm,state`:
  the mathematical Jacobian and preconditioner selections, the SNES reason, Newton
  iterations, residual evaluations, Krylov iterations, the initial norm (empty when it
  was not measured) and final norm, and `state`: `committed`, `committed_unconverged`,
  or `rolled_back`). `picurv summarize --run-dir <run> --table newton` prints it.

A healthy solve on the validated duct case shows the nonlinear norm dropping by
several orders of magnitude in about two Newton iterations with accepted line
search `lambda = 1`.

@section p55_reasons_sec 8. Convergence Reasons and Failure Modes

Do not treat all non-convergence the same — the `SNES`/`KSP` reason identifies the
failure class:

- **`CONVERGED_FNORM_ABS` / `CONVERGED_FNORM_RELATIVE`**: success (absolute or
  relative nonlinear tolerance met).
- **`DIVERGED_MAX_IT`**: hit `snes_max_it` without meeting a tolerance — usually
  under-resolved inner solves or too tight a nonlinear tolerance for the timestep;
  loosen `nonlinear_solver.relative_tolerance` or reduce `dt`.
- **`DIVERGED_LINEAR_SOLVE`**: an inner GMRES solve failed to converge — inspect
  `ksp_converged_reason`; raise `linear_solver.max_iterations` or `gmres.restart`,
  or loosen `linear_solver.relative_tolerance`.
- **`DIVERGED_LINE_SEARCH`**: the backtracking line search could not find a
  sufficient decrease. Two causes are known. At a steady or slowly varying state
  the residual can already sit at the round-off floor of its own evaluation, so no
  step decreases it; the iterate is then committed as not converged (Section 3)
  and the run continues. Observed on a 33² swept-circle laminar pipe at `dt = 0.5`,
  steady to 1e-10 per step: `|R|_inf = 2.7e-9`, or 1.4e-7 of `a0 |U|_inf / dt`.
  A failure away from a steady state, or with non-repeatable nonlinear norms,
  instead points to a residual that is **not deterministic** (a broken Cartesian
  seed, Section 5).
- **GMRES breakdown / slow Krylov convergence**: a stagnating or breaking-down
  inner solve. With a pure residual the default classical Gram--Schmidt is
  sufficient; enabling modified Gram--Schmidt is **not** the intended remedy.
- **Nonlinear stagnation**: the nonlinear norm plateaus above tolerance — often a
  physically stiff step; reduce `dt`.

Troubleshooting workflow: enable `snes_monitor` + `snes_converged_reason` +
`ksp_converged_reason`, reproduce on a short run, and classify by reason before
changing tolerances. If you observe `DIVERGED_LINE_SEARCH` or non-repeatable
nonlinear norms, suspect residual determinism (Section 5) rather than the Krylov
settings.

@section p55_precond_sec 9. Preconditioning Architecture and Status

The Jacobian interface owns creation, registration, update, naming, and cleanup
of the finite-difference/matrix-free operator. The preconditioner model
interface only describes a matrix structure and inserts interior physical
coefficients. The common engine owns matrix creation/preallocation, repeated
zeroing and assembly, constraint and periodic rows, PETSc backend selection,
alias/ownership tracking, and cleanup.

The optional frozen-momentum/point-block matrix is a separate AIJ matrix. For physical rows
it assembles a same-cell 3x3 frozen-coefficient approximation in the current
`F=-R` residual convention. Matrix rows are residual components and columns are the
same-cell contravariant velocity components being differentiated; for
constraint rows it inserts the exact modern derivative (+1 identity for fixed
rows, or +1/-1 for periodic duplicates). Its viscous diagonal carries the same
effective viscosity the residual diffuses with, `nu + nu_t`, using the residual's own
face average of the eddy viscosity; omitting the eddy term left
the matrix modelling a viscous diagonal smaller than the operator's by the
eddy-to-molecular ratio, which on a developed large-eddy simulation is order one or
more.

`FrozenMomentumJacobian_FaceEddyViscosity()` also returns zero on a face lying on a
`WALL`. That branch currently changes no assembled entry, and it does not match the
residual. It changes nothing because the eddy viscosity reaches the matrix only
through the three diagonal entries, so a row carries only the viscosity of its own
axis, and the two coordinates that trigger the branch are exactly the ones
`ClassifyMomentumRow()` classifies as boundary-pinned - those rows take an identity
stamp and never assemble a block at all. Both rules restate one boundary fact: the
wall-normal flux at a no-slip wall is not an unknown. On a wall-resolved face it matches
the residual, which also uses no eddy viscosity there. On a wall-modelled face the residual
applies the wall model's stress instead of any gradient flux, and that stress depends on the
second cell from the wall through the law rather than on the cells either side of the face.
Widening the stencil makes the branch reachable, and an interior row would then need the
law's derivative with respect to that reference velocity in place of a viscosity. Issue #8
tracks this before any preconditioner with a wider stencil. It still intentionally omits pressure, the eddy-viscosity *derivatives* with
respect to velocity, nonorthogonal viscous cross-couplings, the gradient (Clark)
stress, boundary-map derivatives, and body-force derivatives. The eddy viscosity
and the Clark stress are omitted for different reasons, and only one of them was a
judgement call: the eddy term was restored because it changes the viscous diagonal by the
eddy-to-molecular ratio, while the Clark term is higher order and non-diagonal, so
representing it would change what kind of matrix this is.

`PCPBJACOBI` is only the current internal backend mapping; it is not a
user-facing numerical model.

Future additions are localized as follows: add a Jacobian type/mode
beside `MomentumNewtonJacobian_Create/Update`; add a coefficient provider through
`MomentumPreconditionerModelOps`; add matrix metadata through
`MomentumPreconditionerDescription`; and add a validated structure-to-PETSc
backend mapping in `MomentumPreconditionerEngine_Create`. No placeholder modes
are exposed before their implementations exist.

@section p55_cap_pc_sec 9.1 Preconditioner Model Entries

@htmlinclude generated/capability_inventory_momentum_nk_preconditioner.html

@subsection p55_cap_pc_none_sub none

@anchor p55_cap_pc_none

**Identity.** `momentum_solver.newton_krylov.preconditioner.model: none` (the default) -> `-mom_nk_preconditioner_model none`.

**What it does.** Runs the Krylov solve unpreconditioned on the matrix-free Jacobian. No preconditioning matrix is created, assembled, or stored.

**When to choose it.** The default, and the right starting point: it has no assembly cost, no extra memory, and no approximation of its own to be wrong. Move to `frozen_momentum_jacobian` only once Krylov iteration counts are demonstrably the bottleneck on your case.

**Parameters it owns.** None. Setting `preconditioner.structure` alongside this model is a validation error - `none` accepts no matrix structure, because there is no matrix.

**Interactions.** Mutually exclusive with `frozen_momentum_jacobian`. The Krylov method and its tolerances are configured separately under `linear_solver`.

**Diagnostics.** The Krylov iteration count per Newton step is the signal. It is reported by the SNES/KSP monitors described in @ref p55_monitors_sec; a rising count across timesteps is what motivates preconditioning.

**Evidence.** Integration verified - `make unit-newton-krylov` exercises this path.
Production exercised - `turbulent-channel-nk-2026-09-29`, retained at
@ref p55_channel_evidence_sub, uses this model on 144 ranks.

**Limitations.** Iteration counts grow with conditioning, so on stiff or highly stretched grids the unpreconditioned solve can dominate the timestep cost. Supported within the solver's declared scope; one production campaign establishes neither performance scaling nor accuracy for other flows.

@subsection p55_cap_pc_frozen_momentum_jacobian_sub frozen_momentum_jacobian

@anchor p55_cap_pc_frozen_momentum_jacobian

**Identity.** `momentum_solver.newton_krylov.preconditioner.model: frozen_momentum_jacobian` with `preconditioner.structure.type: point_block` -> `-mom_nk_preconditioner_model frozen_momentum_jacobian` and `-mom_nk_preconditioner_structure point_block`.

**What it does.** Assembles a separate AIJ matrix holding a same-cell 3x3 frozen-coefficient momentum block in the current residual convention, and uses it as the preconditioning operator for the matrix-free Jacobian. Constraint rows carry the exact current derivative.

**When to choose it.** When Krylov iteration counts under `none` are the measured bottleneck. Its benefit depends on the grid, state, timestep, and omitted operator terms, so compare Krylov counts and solve time on the intended case.

**Parameters it owns.** `preconditioner.structure.type`, which must be `point_block`. It is not an independent choice: the model determines it, and any other value is a validation error.

**Interactions.** Requires `structure.type: point_block` and is rejected without it. Its viscous diagonal carries the residual's own effective viscosity `nu + nu_t`, so a turbulence model is represented at the level the diagonal can represent it. A wall model is not: the wall-face eddy viscosity is the one place this matrix does not follow the residual, which is harmless only while the stencil stays at zero (issue #8). The matrix still deliberately omits pressure, the eddy-viscosity derivatives with respect to velocity, nonorthogonal viscous cross-couplings, the gradient (Clark) stress, boundary-map derivatives, and body-force derivatives - so its quality degrades as those terms matter more.

**Diagnostics.** Krylov iteration counts before and after are the only meaningful diagnostic. `PCPBJACOBI` appears in PETSc output as the internal backend mapping; it is not a user-facing numerical model and should not be read as one.

**Evidence.** Integration verified - `make unit-newton-krylov` covers model/backend/ownership wiring, exact constraint rows, matrix structure and reuse, and serial/MPI application.
Production exercised - `humphrey-laminar-bend-nk-pointblock-2026-10-07`, a three-grid
curved-duct study on 48 ranks in which all 13,500 steps converged and committed under
this model, retained in @ref p55_bend_evidence_sub; and
`humphrey-turbulent-bend-wmles-2026-10-09`, a wall-modelled LES of the same bend at
Re_D = 40,000 (dynamic Smagorinsky, Werner wall model, dt 0.03) in which all 17,000 steps
over two inlet lengths converged and committed with at most 5 Newton and 30 Krylov
iterations per step, flat over each run.

**Limitations.** Supported for correct execution within the solver's declared scope; **no performance claim is made**, because no run compared it against `none` on the same case. It costs an extra assembled matrix in memory and an assembly per update, and the omitted terms make it a same-cell approximation rather than an approximate Jacobian in any global sense. Its quality falls as the discarded neighbour coupling grows relative to the mass term, so expect rising Krylov counts at large timesteps and on wall-resolved, high-Reynolds-number grids, where the near-wall diffusion number approaches one. The production evidence is a laminar, steady, low-Reynolds case and a wall-modelled LES at Re_D = 40,000 whose first cell sits at y+ ~ 36; a wall-resolved high-Reynolds grid, where the near-wall diffusion number reaches order one, remains untested with the current implementation.

@section p55_validation_sec 10. Validation Coverage

The Newton--Krylov path has two regression levels, the two retained production
measurements, and the analytical refinement study below:

- **Default suite** (`unit-newton-krylov`, part of `make check`): constraint-row
  Jacobian structure, matrix-free vs direct differencing, preconditioning-engine
  model/backend/ownership wiring, small solve/rollback, and residual repeatability.
  The conservation-outlet conditioned-row derivative
  test doubles as a **seed-removal detector**: removing the deterministic
  Cartesian seed makes that row's self-derivative revert to the decoupled
  artifact and the test fails.
- **Opt-in integration regression** (`make unit-momentum-newton-boundary-fixedpoint`,
  one and four ranks): on the production-sized straight duct it advances a real
  physical step 1, then verifies (i) residual purity at the step-2 state
  (immediate and after real MFFD products), (ii) a complete step-2 solve with the
  default classical Gram--Schmidt, (iii) that the converged three-pass solution
  also zeros the 24-pass outlet residual, and (iv) clean pressure projection.

Validated behavior on that case: convergence in about two Newton iterations from
the true projected step-1 state, identical results with classical and modified
Gram--Schmidt, and divergence-free projection, on both one and four ranks.

@subsection p55_bend_evidence_sub 10.1 Retained laminar curved-duct campaign (2026-10-07)

The repository owner approved promotion of `preconditioner.model:
frozen_momentum_jacobian` on this campaign. `tests/tooling/measurement_records.json`,
record `humphrey-laminar-bend-nk-pointblock-2026-10-07`, is the durable source for the
configuration, measurements, acceptance criterion, provenance and limitations. Its
verdict concerns successful production execution, under the same criterion applied
to `none` in @ref p55_channel_evidence_sub.

The case is the Humphrey, Taylor & Whitelaw (1977) square-duct bend: a 90-degree arc
of radius 2.3 duct widths between a 5-width inlet and a 7-width outlet, Re = 790,
fully developed `square_duct_poiseuille` inflow, central convection, the frozen
point block with Eisenstat-Walker linear tolerances, and the `preonly` + `redundant`
multigrid coarse solve. It ran on 32 x 32 x 256, 48 x 48 x 384 and 64 x 64 x 512
cells at commit `0e70cf33bf97`, optimized PETSc 3.20.3, 48 ranks in a 2 x 2 x 12
layout, each to steady state at physical time 60.

Every one of the 13,500 steps converged and committed; Newton took 2 to 5 iterations
and GMRES at most 25 per step, falling to 3 or 4 at steady state. The largest
divergence over any step was 4.6e-10. The near-wall diffusion number was only about
0.03 to 0.05, so the mass term dominated: this is the regime a same-cell block is
built for. The one wall-resolved Re = 40,000 run that collapsed under this model was
built before the transpose fix `d4f5944` and does not describe the present
implementation.

Against the digitised measurements of Humphrey, Taylor & Whitelaw, the 64-cell solution
differs by 0.07 U_b RMS at the bend entry and 0.14 to 0.18 within the bend, while the
48-to-64 refinement changes it by at most 0.013 RMS and a three-grid analysis gives
apparent order 1.9 to 2.7 with a numerical uncertainty of at most 0.03 U_b on the
symmetry plane. That comparison is exploratory and outside the verdict.

@subsection p55_channel_evidence_sub 10.2 Retained turbulent-channel campaign (2026-09-29)

The repository owner approved promotion of the solver and `preconditioner.model:
none` after this campaign closed the previously recorded production-size gap.
`tests/tooling/measurement_records.json`, record
`turbulent-channel-nk-2026-09-29`, is the durable source for the configuration,
measurements, acceptance criterion, provenance hashes, and limitations. Its verdict
concerns successful production execution. The DNS comparison below remains
exploratory; it does not establish quantitative turbulent-flow accuracy.

The run used commit `e37e868821beae3732b97cce8c0c6bc125914b82`, PETSc 3.20.3
debug, OpenMPI 4.1.5, and 144 Slurm ranks with a 4 x 4 x 9 decomposition.
The grid had 96 x 96 x 256 physical cells in spanwise, wall-normal, and streamwise
directions, respectively, spanning 2 pi x 2 x 4 pi, with stretched wall-normal
spacing. It used a single block, no-slip walls, periodic spanwise boundaries,
constant-flux streamwise forcing, bulk target 1, viscosity 1/2800, and timestep
0.005. Momentum used central convection, matrix-free finite differences, SNES
`newtonls` with backtracking, GMRES, and no preconditioner; pressure used FGMRES
and four-level multigrid. LES, wall functions, IBM, and particles were disabled.

The supplied continuation logs cover steps 10,001 through 20,000. Every one of
those 10,000 steps reports a converged Newton solve and committed state; maximum
logged divergence is 5.26e-11. Logs for startup steps 0 through 10,000 were not
available for this audit. The step-20,000 checkpoint contains 1,999 accepted
statistics samples with total time weight 49.975, last sample step 19,996, and
one restart inside the statistics window. This establishes continuation of the
accumulators; it is not a comparison against an uninterrupted run.

The comparison uses the Lee--Moser Re_tau = 182.088
[mean profile](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_0180_mean_prof.dat)
and [velocity fluctuations](https://turbulence.oden.utexas.edu/channel2015/data/LM_Channel_0180_vel_fluc_prof.dat).
Here h = 1; streamwise velocity is the k component and wall-normal velocity is
the j component. Plane-averaged checkpoint statistics are compared at equal
wall distance y/h. Wall friction is inferred from a no-slip quadratic fit to
the first two cell-center means at each wall; the two wall stresses are averaged
before taking the square root for u_tau. It is not a recorded solver traction.
Skin friction is Cf = 2 u_tau^2 / Ub^2. The reference Cf uses its reported
viscosity, friction Reynolds number, and bulk velocity.

| Retained quantity | Channel run | Lee--Moser reference |
| --- | ---: | ---: |
| Bulk velocity | 0.9999903 | 1 |
| Inferred Re_tau | 202.876 | 182.088 |
| Cf | 0.01049987 | 0.00812326 |
| Peak Reynolds shear, -uv / Ub^2 | 0.00392530 | 0.00295518 |
| Peak Reynolds shear, -uv / u_tau^2 (each flow's own u_tau) | 0.7477 | 0.7276 |
| Centerline velocity / Ub | 1.18153 | 1.16426 |

The run's friction is 29.3% above the reference and its bulk-normalized shear
peak is 32.8% above it. Rescaling by each flow's own friction velocity reduces
the shear-peak difference to 2.8%; that rescaling does not remove the friction
error. The internal total-shear residual has an interior RMS of 1.22% of the
inferred wall stress. This balance is a consistency check, not independent DNS
validation.

Separate halves reconstructed from the weighted checkpoint accumulators give
Re_tau 203.584 then 202.166, volume-averaged temporal TKE 0.00876582 then
0.00899821, and peak -uv/Ub^2 0.00390817 then 0.00394227. Full-window TKE is
0.00911349; variation of the mean between halves adds variance, so it need not
lie between the two half-window TKE values. These two blocks do not establish
a confidence interval. Spectra were produced from 51 checkpoints, but no DNS
spectrum acceptance test was performed.

| Surface exercised (experimental at the time) | Lifecycle decision from this run |
| --- | --- |
| `momentum.newton_krylov`, `momentum.solver: Newton Krylov`, `momentum.nk_preconditioner: none` | Supported within the declared scope; record the campaign under production evidence |
| `cluster.scheduling` | Remained experimental after this run: Slurm submission and dependent post-processing ran, but live cancellation, graceful cancellation, and accounting reconciliation were not checked. Since promoted to supported; see its subsystem record |
| `workspace.asset_lifecycle` | Remained experimental after this run: manifest records content-addressed grid/IC materialization through hardlinks; cluster import modes, campaign-scale reuse, reflinks, and remote-backed pruning were not checked. Since promoted to supported; see its subsystem record |

Statistics, spectra, initial-condition generation, periodic forcing, and restart
already have supported records. Asset materialization through hardlinks does
not establish that the selectable `workspace.input_import_mode: hardlink`
operation was invoked. The frozen-Jacobian preconditioner, LES, wall functions,
storage operations, and parameter sweeps were not exercised by this campaign.
No refinement study, solver-strategy comparison, parallel scaling measurement,
or fully converged DNS validation is claimed.

@subsection p55_pipe_evidence_sub 10.3 Hagen-Poiseuille refinement on the swept circle (2026-10-10)

`tests/tooling/measurement_records.json`, record `pipe-poiseuille-nk-three-grid-2026-10-10`,
is the durable source. Laminar flow at `nu = 0.1` through the square-to-disc circle
section, 9, 17 and 33 cells across, periodic `initial_flux` along a straight path,
`dt = 0.5` for 120 steps, with the frozen point-block preconditioner, ran at commit
`46eaa7f`. Against the exact profile `2 U_b (1 - r^2)` the area-weighted relative RMS
error was 1.81e-2, 5.08e-3 and 1.31e-3, observed order 2.00 then 2.04. The worst
non-orthogonality of this section is about 80 degrees.

The 33-cell run is also the case that exposed the failure policy in Section 3: at step
69, steady to 1e-10 per step, the line search failed at a residual of 1.4e-7 of
`a0 |U|_inf / dt`. That step is now committed as not converged, and the other 119
converged. The dual-time solver did not converge at 33 cells and this `dt`; see
@ref p24_limits_sec.

@section p55_vs_jameson_sec 11. Differences from Dual-Time Picard--Jameson

| Aspect | Newton--Krylov | Dual-Time Picard--Jameson |
| --- | --- | --- |
| Linearization | true Newton (matrix-free `Jv`) | Picard fixed-point / pseudo-time smoothing |
| Inner solve | PETSc `SNES` + GMRES | staged Jameson RK pseudo-time |
| Main controls | SNES/KSP tolerances, GMRES restart | pseudo-CFL, pseudo-iterations |
| Maturity | newer, narrow validated scope (Section 1) | established, broadly exercised |
| Failure surface | SNES/KSP convergence reasons | pseudo-CFL rollback / rejection |
| Unconverged step | commit if residual fell, else stop (@ref p31_nonconvergence_sec) | commit last accepted state (@ref p31_nonconvergence_sec) |

See @ref 24_Dual_Time_Picard_Jameson_RK for the Picard--Jameson solver and
@ref 31_Momentum_Solvers for selection guidance.

@section p55_refs_sec 12. Related Pages

- **@ref 31_Momentum_Solvers** — momentum-solver selection and status.
- **@ref 24_Dual_Time_Picard_Jameson_RK** — the alternative momentum solver.
- **@ref 08_Solver_Reference** — authoritative configuration reference.
- **@ref 09_Monitor_Reference** — monitor keys and log locations.
- **@ref 23_Fractional_Step_Method** — the projection workflow the solver plugs into.

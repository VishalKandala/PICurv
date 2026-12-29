@page 23_Fractional_Step_Method Fractional-Step (Projection) Method

@anchor _Fractional_Step_Method

PICurv uses a projection-style incompressible update: momentum predictor, pressure correction, velocity projection.

@tableofcontents

@dotfile fractional_step.dot "One physical timestep of the fractional-step scheme"

@note Diagram shows the sequence as implemented. The discrete forms of each stage are
not yet written on this page - see the scaffolding note at the end. Flagged for owner
validation of the scientific interpretation.


@section p23_equations_sec 1. Discrete Method Skeleton

Given velocity \f$\mathbf{u}^n\f$, the solver computes a provisional field \f$\mathbf{u}^*\f$ from momentum terms, then solves pressure correction:

\f[
\nabla^2 \phi = \frac{1}{\Delta t}\nabla\cdot\mathbf{u}^*,
\f]

followed by:

\f[
\mathbf{u}^{n+1} = \mathbf{u}^* - \Delta t\nabla\phi,
\qquad
p^{n+1}=p^n+\phi.
\f]

In curvilinear form, gradient components use metric terms (`ICsi/IEta/IZet`, etc.) and Jacobian inverses in the projection kernel.

@section p23_implementation_sec 2. Code Path In PICurv

- stage orchestrator: @ref FlowSolver
- momentum residual assembly: @ref ComputeRHS
- pressure solve (MG/KSP): @ref PoissonSolver_Multigrid
- pressure update: @ref UpdatePressure
- velocity projection: @ref ProjectVelocity

@ref ProjectVelocity applies the same boundary-aware face-gradient stencil as the pressure operator, corrects the periodic seam faces, and then refreshes ghosts and reconstructs the Cartesian velocity with `Contra2Cart`.

@section p23_boundary_sec 3. Boundary and Geometry Handling

Key implementation details:

- one-sided derivative stencils are used when centered stencils touch a cell that is not fluid (`CellType` checks),
- periodic edges are corrected in dedicated boundary loops,
- driven-periodic channel cases call the flux-profile corrector in projection path.

These are part of why projection behavior in PICurv differs from simplified textbook pseudocode.

@section p23_runtime_sec 4. Diagnostics To Watch

For projection health, monitor:

- continuity/divergence diagnostics after correction,
- Poisson KSP convergence history logs,
- step-to-step stability of pressure and corrected velocity.

Persistent divergence or noisy pressure correction usually indicates a Poisson tuning, grid-quality, or BC consistency issue.

@section p23_refs_sec 5. Related Pages

- **@ref 24_Dual_Time_Picard_Jameson_RK**
- **@ref 25_Pressure_Poisson_GMRES_Multigrid**
- **@ref 39_Common_Fatal_Errors**

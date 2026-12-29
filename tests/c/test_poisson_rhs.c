/**
 * @file test_poisson_rhs.c
 * @brief C unit tests for Poisson, RHS, body-force, and diffusivity helpers.
 */

#include "test_support.h"

#include "poisson.h"
#include "rhs.h"
#include "ParticlePhysics.h"
#include "setup.h"
#include "verification_sources.h"
/**
 * @brief Allocates Poisson/RHS support vectors required by the tests.
 */

static PetscErrorCode EnsurePoissonAndRhsVectors(UserCtx *user)
{
    PetscFunctionBeginUser;
    if (!user->Phi) PetscCall(DMCreateGlobalVector(user->da, &user->Phi));
    if (!user->lPhi) PetscCall(DMCreateLocalVector(user->da, &user->lPhi));
    if (!user->Aj) PetscCall(DMCreateGlobalVector(user->da, &user->Aj));
    if (!user->lAj) PetscCall(DMCreateLocalVector(user->da, &user->lAj));
    if (!user->Diffusivity) PetscCall(DMCreateGlobalVector(user->da, &user->Diffusivity));
    if (!user->lDiffusivity) PetscCall(DMCreateLocalVector(user->da, &user->lDiffusivity));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that pressure updates add the correction potential.
 */

static PetscErrorCode TestUpdatePressureAddsPhi(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(EnsurePoissonAndRhsVectors(user));
    PetscCall(VecSet(user->P, 1.0));
    PetscCall(VecSet(user->Phi, 0.25));

    PetscCall(UpdatePressure(user));
    PetscCall(PicurvAssertVecConstant(user->P, 1.25, 1.0e-12, "UpdatePressure should add Phi into P"));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that the Poisson RHS is zero for zero-divergence velocity.
 */

static PetscErrorCode TestPoissonRHSZeroDivergence(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    Vec B = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(EnsurePoissonAndRhsVectors(user));

    simCtx->dt = 0.5;
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(VecSet(user->Aj, 1.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Aj, INSERT_VALUES, user->lAj));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Aj, INSERT_VALUES, user->lAj));

    PetscCall(VecDuplicate(user->P, &B));
    PetscCall(ComputePoissonRHS(user, B));
    PetscCall(PicurvAssertVecConstant(B, 0.0, 1.0e-12, "zero velocity divergence should produce zero Poisson RHS"));
    PetscCall(PicurvAssertRealNear(0.0, simCtx->poissonSourceImbalance, 1.0e-12, "global Poisson RHS sum should be zero"));

    PetscCall(VecDestroy(&B));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests the body-force dispatcher across supported source terms.
 */

static PetscErrorCode TestComputeBodyForcesDispatcher(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    Vec rct = NULL;
    Cmpnts ***rct_arr = NULL;
    Cmpnts ***l_csi = NULL;
    Cmpnts ***l_eta = NULL;
    Cmpnts ***l_zet = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(VecDuplicate(user->Ucont, &rct));
    PetscCall(VecZeroEntries(rct));

    user->boundary_faces[BC_FACE_NEG_X].face_id = BC_FACE_NEG_X;
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = PERIODIC;
    user->boundary_faces[BC_FACE_NEG_X].handler_type = BC_HANDLER_PERIODIC_DRIVEN_CONSTANT_FLUX;
    user->boundary_faces[BC_FACE_POS_X].face_id = BC_FACE_POS_X;
    user->boundary_faces[BC_FACE_POS_X].mathematical_type = PERIODIC;
    user->boundary_faces[BC_FACE_POS_X].handler_type = BC_HANDLER_PERIODIC_DRIVEN_CONSTANT_FLUX;
    simCtx->bulkVelocityCorrection = 2.0;
    simCtx->dt = 1.0;
    simCtx->forceScalingFactor = 1.0;
    simCtx->drivingForceMagnitude = 0.0;
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMDAVecGetArray(user->fda, user->lCsi, &l_csi));
    PetscCall(DMDAVecGetArray(user->fda, user->lEta, &l_eta));
    PetscCall(DMDAVecGetArray(user->fda, user->lZet, &l_zet));
    l_csi[1][1][1].x = 1.0; l_csi[1][1][1].y = 0.0; l_csi[1][1][1].z = 0.0;
    l_eta[1][1][1].x = 0.0; l_eta[1][1][1].y = 1.0; l_eta[1][1][1].z = 0.0;
    l_zet[1][1][1].x = 0.0; l_zet[1][1][1].y = 0.0; l_zet[1][1][1].z = 1.0;
    PetscCall(DMDAVecRestoreArray(user->fda, user->lZet, &l_zet));
    PetscCall(DMDAVecRestoreArray(user->fda, user->lEta, &l_eta));
    PetscCall(DMDAVecRestoreArray(user->fda, user->lCsi, &l_csi));

    PetscCall(ComputeBodyForces(user, rct));
    PetscCall(DMDAVecGetArrayRead(user->fda, rct, &rct_arr));
    PetscCall(PicurvAssertRealNear(1.5, simCtx->drivingForceMagnitude, 1.0e-12,
                                   "ComputeBodyForces should update the driven-flow controller magnitude"));
    PetscCall(PicurvAssertRealNear(0.0, rct_arr[1][1][1].y, 1.0e-12, "ComputeBodyForces should keep y unchanged"));
    PetscCall(PicurvAssertRealNear(0.0, rct_arr[1][1][1].z, 1.0e-12, "ComputeBodyForces should keep z unchanged"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, rct, &rct_arr));

    PetscCall(VecDestroy(&rct));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests Eulerian diffusivity for the molecular-only configuration.
 */

static PetscErrorCode TestComputeEulerianDiffusivityMolecularOnly(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscReal ***diff_arr = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(EnsurePoissonAndRhsVectors(user));

    simCtx->ren = 2.0;
    simCtx->schmidt_number = 4.0;
    simCtx->les = PETSC_FALSE;
    PetscCall(VecZeroEntries(user->Diffusivity));

    PetscCall(ComputeEulerianDiffusivity(user));
    PetscCall(DMDAVecGetArrayRead(user->da, user->Diffusivity, &diff_arr));
    PetscCall(PicurvAssertRealNear(0.125, diff_arr[1][1][1], 1.0e-12, "molecular diffusivity interior value"));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Diffusivity, &diff_arr));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that convection vanishes for a quiescent field.
 */

static PetscErrorCode TestConvectionZeroField(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    Vec conv = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecDuplicate(user->lUcont, &conv));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Ucat, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));

    PetscCall(ComputeConvection(user, user->lUcont, user->lUcat, conv));
    PetscCall(PicurvAssertVecConstant(conv, 0.0, 1.0e-12, "Convection should vanish for a quiescent field"));

    PetscCall(VecDestroy(&conv));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Global maxima of |Conv| over the owned interior cells beside a wall (i or j at its first
 *        or last interior index) and beside the +zeta outlet (k = mz - 2), as {wall, outlet}.
 */
static PetscErrorCode MaxConvectionBesideWallsAndOutlet(UserCtx *user, Vec conv, PetscReal peak[2])
{
    const DMDALocalInfo *info = &user->info;
    const Cmpnts      ***c = NULL;
    PetscInt             lo[3], hi[3];
    PetscReal            local[2] = {0.0, 0.0};

    PetscFunctionBeginUser;
    GetOwnedInteriorCellBounds(info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(user->fda, conv, (void *)&c));
    for (PetscInt k = lo[2]; k < hi[2]; k++)
        for (PetscInt j = lo[1]; j < hi[1]; j++)
            for (PetscInt i = lo[0]; i < hi[0]; i++) {
                const PetscReal v = PetscMax(PetscAbsReal(c[k][j][i].x),
                                             PetscMax(PetscAbsReal(c[k][j][i].y), PetscAbsReal(c[k][j][i].z)));
                if (i == 1 || i == info->mx - 2 || j == 1 || j == info->my - 2) local[0] = PetscMax(local[0], v);
                if (k == info->mz - 2) local[1] = PetscMax(local[1], v);
            }
    PetscCall(DMDAVecRestoreArrayRead(user->fda, conv, (void *)&c));
    PetscCallMPI(MPI_Allreduce(local, peak, 2, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
    PetscFunctionReturn(0);
}

/**
 * @brief Adds @p delta to the w component of the owned outlet dummy cells (k = mz - 1) or of the
 *        owned -xi wall dummy cells (i = 0) in the local Ucat, leaving edges and corners alone.
 */
static PetscErrorCode PerturbLocalDummyW(UserCtx *user, PetscBool outlet, PetscReal delta)
{
    const DMDALocalInfo *info = &user->info;
    Cmpnts            ***u = NULL;
    PetscInt             lo[3], hi[3];

    PetscFunctionBeginUser;
    GetOwnedInteriorCellBounds(info, lo, hi);
    PetscCall(DMDAVecGetArray(user->fda, user->lUcat, &u));
    if (outlet && info->zs + info->zm == info->mz) {
        for (PetscInt j = lo[1]; j < hi[1]; j++)
            for (PetscInt i = lo[0]; i < hi[0]; i++) u[info->mz - 1][j][i].z += delta;
    } else if (!outlet && info->xs == 0) {
        for (PetscInt k = lo[2]; k < hi[2]; k++)
            for (PetscInt j = lo[1]; j < hi[1]; j++) u[k][j][0].z += delta;
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->lUcat, &u));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that convection of uniform axial flow leaves no source beside the no-slip walls
 *        or the conservation outlet, for central differencing and for QUICK (issue #38).
 * @details The tiny runtime fixture (noslip walls on xi and eta, a uniform prescribed inlet on
 *          -zeta, a conservation outlet on +zeta, w = 1.5) goes through the real fresh-start
 *          boundary path and ComputeRHS's own Ucat refresh. The premises are checked first:
 *          interior w = 1.5, zero flux on every wall face, the no-slip image -1.5 in the wall
 *          dummy cells, the last cell's velocity in the outlet dummy cells and a positive outlet
 *          flux. Then, per scheme, Conv must vanish in the wall- and outlet-adjacent cells.
 *          Two controls show what the zero means: a perturbed outlet dummy must produce an
 *          outlet source, since the outlet-face stencil reads it; a perturbed wall dummy must
 *          not produce a wall source, since in parallel flow every wall-normal face flux is
 *          zero and each stencil term is weighted by it. Fails if the outlet dummy stops holding
 *          the last cell's velocity, or if a wall face carries flux.
 */
static PetscErrorCode TestConvectionUniformFlowBesideWallsAndOutlet(void)
{
    SimCtx              *simCtx = NULL;
    UserCtx             *user = NULL;
    char                 tmpdir[PETSC_MAX_PATH_LEN];
    const FieldId        cell_fields[] = {FIELD_ID_UCAT};
    const PetscReal      w = 1.5;
    Vec                  conv = NULL;
    PetscReal            peak[2], tol;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContext(NULL, PETSC_FALSE, &simCtx, &user, tmpdir, sizeof(tmpdir)));
    PetscCall(InitializeEulerianState(simCtx));
    /* ComputeRHS's own prologue, so Conv sees the Ucat the momentum residual sees. */
    PetscCall(Contra2Cart(user));
    PetscCall(SynchronizePeriodicCellFields(user, 1, cell_fields));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCAT));

    {
        const DMDALocalInfo *info = &user->info;
        const Cmpnts      ***u = NULL, ***f = NULL;
        PetscInt             lo[3], hi[3];
        PetscReal            local[5] = {0.0, 0.0, 0.0, 0.0, PETSC_MAX_REAL}, global[5];

        GetOwnedInteriorCellBounds(info, lo, hi);
        PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, (void *)&u));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcont, (void *)&f));
        for (PetscInt k = lo[2]; k < hi[2]; k++)
            for (PetscInt j = lo[1]; j < hi[1]; j++)
                for (PetscInt i = lo[0]; i < hi[0]; i++) {
                    local[0] = PetscMax(local[0], PetscAbsReal(u[k][j][i].x) + PetscAbsReal(u[k][j][i].y) +
                                                  PetscAbsReal(u[k][j][i].z - w));
                    if (i == 1) local[1] = PetscMax(local[1], PetscAbsReal(f[k][j][0].x));
                    if (i == info->mx - 2) local[1] = PetscMax(local[1], PetscAbsReal(f[k][j][i].x));
                    if (j == 1) local[1] = PetscMax(local[1], PetscAbsReal(f[k][0][i].y));
                    if (j == info->my - 2) local[1] = PetscMax(local[1], PetscAbsReal(f[k][j][i].y));
                    if (i == 1) local[2] = PetscMax(local[2], PetscAbsReal(u[k][j][0].z + w));
                    if (j == info->my - 2) local[2] = PetscMax(local[2], PetscAbsReal(u[k][j + 1][i].z + w));
                    if (k == info->mz - 2) {
                        local[3] = PetscMax(local[3], PetscAbsReal(u[k + 1][j][i].z - u[k][j][i].z));
                        local[4] = PetscMin(local[4], f[k][j][i].z);
                    }
                }
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcont, (void *)&f));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, (void *)&u));
        PetscCallMPI(MPI_Allreduce(local, global, 4, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
        PetscCallMPI(MPI_Allreduce(&local[4], &global[4], 1, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD));
        PetscCall(PicurvAssertRealNear(0.0, global[0], 1.0e-12, "interior Ucat should be the uniform (0, 0, 1.5)"));
        PetscCall(PicurvAssertRealNear(0.0, global[1], 1.0e-14, "every wall face should carry zero flux"));
        PetscCall(PicurvAssertRealNear(0.0, global[2], 1.0e-12, "a wall dummy cell should hold the no-slip image -w"));
        PetscCall(PicurvAssertRealNear(0.0, global[3], 1.0e-14, "an outlet dummy cell should hold the last cell's velocity"));
        PetscCall(PicurvAssertBool((PetscBool)(global[4] > 0.0), "every outlet face should carry outflow"));
        /* Each face flux is about Ucont * w; round-off in the differences is far below this. */
        tol = 1.0e-12 * global[4] * w;
    }

    PetscCall(VecDuplicate(user->lUcont, &conv));
    for (PetscInt scheme = 0; scheme < 2; scheme++) {
        const char *name = scheme ? "central" : "QUICK";
        char        msg[256];

        simCtx->central = scheme;
        PetscCall(ComputeConvection(user, user->lUcont, user->lUcat, conv));
        PetscCall(MaxConvectionBesideWallsAndOutlet(user, conv, peak));
        PetscCall(PetscSNPrintf(msg, sizeof(msg), "%s: uniform flow should leave no source beside a wall", name));
        PetscCall(PicurvAssertRealNear(0.0, peak[0], tol, msg));
        PetscCall(PetscSNPrintf(msg, sizeof(msg), "%s: uniform outflow should leave no source beside the outlet", name));
        PetscCall(PicurvAssertRealNear(0.0, peak[1], tol, msg));

        /* Controls. The wall image is never weighted in parallel flow; the outlet dummy is. */
        PetscCall(PerturbLocalDummyW(user, PETSC_FALSE, 0.5));
        PetscCall(ComputeConvection(user, user->lUcont, user->lUcat, conv));
        PetscCall(MaxConvectionBesideWallsAndOutlet(user, conv, peak));
        PetscCall(PetscSNPrintf(msg, sizeof(msg), "%s: the wall image should not enter parallel-flow convection", name));
        PetscCall(PicurvAssertRealNear(0.0, peak[0], tol, msg));
        PetscCall(PerturbLocalDummyW(user, PETSC_FALSE, -0.5));
        PetscCall(PerturbLocalDummyW(user, PETSC_TRUE, 0.5));
        PetscCall(ComputeConvection(user, user->lUcont, user->lUcat, conv));
        PetscCall(MaxConvectionBesideWallsAndOutlet(user, conv, peak));
        PetscCall(PetscSNPrintf(msg, sizeof(msg), "%s: the outlet-face flux should read the outlet dummy cell", name));
        PetscCall(PicurvAssertBool((PetscBool)(peak[1] > 1.0e6 * tol), msg));
        PetscCall(PerturbLocalDummyW(user, PETSC_TRUE, -0.5));
    }

    PetscCall(VecDestroy(&conv));
    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that viscous terms vanish for a uniform field.
 */

static PetscErrorCode TestViscousUniformField(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    Vec visc = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecDuplicate(user->lUcont, &visc));
    PetscCall(VecSet(user->Ucont, 1.0));
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));

    PetscCall(ComputeViscous(user, user->lUcat, visc));
    PetscCall(PicurvAssertVecConstant(visc, 0.0, 1.0e-12, "Viscous should vanish for a uniform field"));

    PetscCall(VecDestroy(&visc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that a wall-modelled face carries the stored wall stress and no gradient flux.
 *
 * The wall model acts only through this face, so the check is the one that matters: with a
 * resolved velocity whose gradient flux would vanish everywhere, the first cell's viscous term
 * must be exactly minus the stored stress times the face area, and it must vanish again once
 * the wall model is off, when the face reverts to its gradient flux.
 */
static PetscErrorCode TestViscousWallModelledFaceCarriesTheStoredStress(void)
{
    SimCtx   *simCtx = NULL;
    UserCtx  *user = NULL;
    Vec       visc = NULL;
    Cmpnts ***stress = NULL, ***v = NULL;
    const PetscReal tau = 0.37;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecDuplicate(user->lUcont, &visc));
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    user->boundary_faces[BC_FACE_NEG_X].handler_type = BC_HANDLER_WALL_NOSLIP;

    PetscCall(DMCreateGlobalVector(user->fda, &user->Wall_Stress));
    PetscCall(DMCreateLocalVector(user->fda, &user->lWall_Stress));
    PetscCall(VecSet(user->Wall_Stress, 0.0));
    PetscCall(DMDAVecGetArray(user->fda, user->Wall_Stress, &stress));
    for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; ++k)
    for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; ++j)
        if (user->info.xs == 0) stress[k][j][0].y = tau;
    PetscCall(DMDAVecRestoreArray(user->fda, user->Wall_Stress, &stress));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Wall_Stress, INSERT_VALUES, user->lWall_Stress));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Wall_Stress, INSERT_VALUES, user->lWall_Stress));

    simCtx->wallfunction = WALL_FUNCTION_WERNER;
    PetscCall(ComputeViscous(user, user->lUcat, visc));
    PetscCall(DMDAVecGetArrayRead(user->fda, visc, &v));
    PetscCall(PicurvAssertRealNear(-tau, v[2][2][1].y, 1.0e-12,
                                   "the first cell must receive minus the stored stress times the unit face area"));
    PetscCall(PicurvAssertRealNear(0.0, v[2][2][2].y, 1.0e-12,
                                   "a cell away from the wall must not see the wall stress"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, visc, &v));

    simCtx->wallfunction = 0;
    PetscCall(ComputeViscous(user, user->lUcat, visc));
    PetscCall(DMDAVecGetArrayRead(user->fda, visc, &v));
    PetscCall(PicurvAssertRealNear(0.0, v[2][2][1].y, 1.0e-12,
                                   "without a wall model the face must carry its gradient flux, zero here"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, visc, &v));

    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&visc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Rescales the minimal fixture's unit metrics to cubic cells of edge h.
 */
static PetscErrorCode ScaleMinimalMetricsToSpacing(UserCtx *user, PetscReal h)
{
    Vec area_vectors[12] = {user->Csi, user->Eta, user->Zet, user->ICsi, user->IEta, user->IZet,
                            user->JCsi, user->JEta, user->JZet, user->KCsi, user->KEta, user->KZet};
    Vec local_area[12]   = {user->lCsi, user->lEta, user->lZet, user->lICsi, user->lIEta, user->lIZet,
                            user->lJCsi, user->lJEta, user->lJZet, user->lKCsi, user->lKEta, user->lKZet};
    Vec jacobians[4]     = {user->Aj, user->IAj, user->JAj, user->KAj};
    Vec local_jac[4]     = {user->lAj, user->lIAj, user->lJAj, user->lKAj};

    PetscFunctionBeginUser;
    for (PetscInt v = 0; v < 12; ++v) {
        PetscCall(VecScale(area_vectors[v], h * h));   /* a face of a cube of edge h */
        PetscCall(DMGlobalToLocalBegin(user->fda, area_vectors[v], INSERT_VALUES, local_area[v]));
        PetscCall(DMGlobalToLocalEnd(user->fda, area_vectors[v], INSERT_VALUES, local_area[v]));
    }
    for (PetscInt v = 0; v < 4; ++v) {
        PetscCall(VecSet(jacobians[v], 1.0 / (h * h * h)));
        PetscCall(DMGlobalToLocalBegin(user->da, jacobians[v], INSERT_VALUES, local_jac[v]));
        PetscCall(DMGlobalToLocalEnd(user->da, jacobians[v], INSERT_VALUES, local_jac[v]));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Returns the Clark contribution over the molecular viscous one, per unit x, at one cell.
 *
 * @details The field is u_x = x^2 on cubic cells of edge h, so du/dx = 2x and the exact
 *          gradient-model stress tau_11 = (h^2/12)(du/dx)^2 varies along x. Both the
 *          model's and viscosity's contributions leave ComputeViscous() through the same flux
 *          differences, so their ratio does not depend on how ComputeViscous() normalizes its
 *          output.
 */
static PetscErrorCode ClarkToMolecularRatioPerX(PetscReal h, PetscInt probe, PetscReal *ratio_per_x)
{
    SimCtx   *simCtx = NULL;
    UserCtx  *user = NULL;
    Vec       molecular = NULL, with_clark = NULL;
    Cmpnts ***ucat = NULL, ***visc0 = NULL, ***visc1 = NULL;
    const PetscInt n = 10, mid = n / 2;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, n, n, n));
    PetscCall(ScaleMinimalMetricsToSpacing(user, h));
    simCtx->ren = 1.0;
    simCtx->les = NO_LES_MODEL;

    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; ++k)
    for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; ++j)
    for (PetscInt i = user->info.xs; i < user->info.xs + user->info.xm; ++i) {
        const PetscReal x = (i - 0.5) * h;   /* cell centre */
        ucat[k][j][i].x = x * x; ucat[k][j][i].y = 0.0; ucat[k][j][i].z = 0.0;
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(VecSet(user->lUcont, 0.0));

    PetscCall(VecDuplicate(user->lUcont, &molecular));
    PetscCall(VecDuplicate(user->lUcont, &with_clark));
    simCtx->les_gradient_model = 0;
    PetscCall(ComputeViscous(user, user->lUcat, molecular));
    simCtx->les_gradient_model = 1;
    PetscCall(ComputeViscous(user, user->lUcat, with_clark));

    PetscCall(DMDAVecGetArrayRead(user->fda, molecular, &visc0));
    PetscCall(DMDAVecGetArrayRead(user->fda, with_clark, &visc1));
    {
        const PetscReal v_molecular = visc0[mid][mid][probe].x;
        const PetscReal v_clark     = visc1[mid][mid][probe].x - v_molecular;
        PetscCheck(PetscAbsReal(v_molecular) > 0.0, PETSC_COMM_SELF, PETSC_ERR_PLIB,
                   "The molecular viscous term vanished at the probe; the fixture is wrong.");
        *ratio_per_x = (v_clark / v_molecular) / ((probe - 0.5) * h);
    }
    PetscCall(DMDAVecRestoreArrayRead(user->fda, with_clark, &visc1));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, molecular, &visc0));
    PetscCall(VecDestroy(&with_clark));
    PetscCall(VecDestroy(&molecular));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the Clark gradient model scales as the square of the filter width.
 *
 * @details The gradient-model stress is tau_ij = (Delta_k^2/12) du_i/dx_k du_j/dx_k, so
 *          for a fixed physical field its force grows as Delta^2 relative to the
 *          molecular viscous force. Halving the spacing must therefore divide the
 *          Clark-to-molecular ratio at a given x by four. Fixtures with unit cells hide
 *          any error in the power of Delta, which is why the spacing is varied here.
 */
static PetscErrorCode TestClarkGradientModelScalesWithFilterWidthSquared(void)
{
    PetscReal coarse = 0.0, fine = 0.0;

    PetscFunctionBeginUser;
    /* Probe cells chosen so the two spacings give comparable x without being on a
       boundary: cell 5 at h = 0.2 and cell 5 at h = 0.1. The ratio is per unit x. */
    PetscCall(ClarkToMolecularRatioPerX(0.2, 5, &coarse));
    PetscCall(ClarkToMolecularRatioPerX(0.1, 5, &fine));
    PetscCall(PicurvAssertBool((PetscBool)(coarse < 0.0 && fine < 0.0),
                               "the gradient model removes momentum where du/dx grows along x"));
    PetscCall(PicurvAssertRealNear(4.0, coarse / fine, 1.0e-8,
                                   "halving the filter width divides the gradient-model force by four"));
    /* Exact value: the molecular flux carries both halves of the symmetric stress,
       2 nu du/dx per unit area, so its difference across a cell is 4 nu h^3 for
       u = x^2; the model's is -(2/3) h^5 x. Their ratio per unit x is -h^2/(6 nu),
       which pins the 1/12 coefficient as well as the power of Delta. */
    PetscCall(PicurvAssertRealNear(-0.2 * 0.2 / 6.0, coarse, 1.0e-10,
                                   "gradient-model force matches (Delta^2/12) du/dx du/dx at h = 0.2"));
    PetscCall(PicurvAssertRealNear(-0.1 * 0.1 / 6.0, fine, 1.0e-10,
                                   "gradient-model force matches (Delta^2/12) du/dx du/dx at h = 0.1"));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the full RHS remains zero without forcing on a quiescent field.
 */

static PetscErrorCode TestComputeRHSZeroFieldNoForcing(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Ucat, 0.0));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));

    PetscCall(ComputeRHS(user, user->Rhs));
    PetscCall(PicurvAssertVecConstant(user->Rhs, 0.0, 1.0e-12, "ComputeRHS should remain zero without forcing on a quiescent field"));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests diffusivity-gradient computation on a constant field.
 */

static PetscErrorCode TestComputeEulerianDiffusivityGradientConstantField(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecSet(user->Diffusivity, 0.75));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Diffusivity, INSERT_VALUES, user->lDiffusivity));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Diffusivity, INSERT_VALUES, user->lDiffusivity));

    PetscCall(ComputeEulerianDiffusivityGradient(user));
    PetscCall(PicurvAssertVecConstant(user->DiffusivityGradient, 0.0, 1.0e-12, "constant diffusivity should yield zero diffusivity gradient"));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests verification-driven linear diffusivity override and its gradient.
 */

static PetscErrorCode TestComputeEulerianDiffusivityVerificationLinearX(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscReal ***diff_arr = NULL;
    Cmpnts ***grad_arr = NULL;
    Cmpnts ***cent = NULL;
    const PetscReal gamma0 = 0.5;
    const PetscReal slope_x = 0.25;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PetscStrncpy(simCtx->eulerianSource, "analytical", sizeof(simCtx->eulerianSource)));
    PetscCall(VerificationFieldCompile("0.5 + 0.25*x", &simCtx->verificationDiffusivity));

    PetscCall(PicurvAssertBool(VerificationDiffusivityOverrideActive(simCtx),
                               "verification diffusivity override should report as active"));
    PetscCall(ComputeEulerianDiffusivity(user));
    PetscCall(ComputeEulerianDiffusivityGradient(user));

    PetscCall(DMDAVecGetArrayRead(user->da, user->Diffusivity, &diff_arr));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Cent, &cent));
    PetscCall(PicurvAssertRealNear(gamma0 + slope_x * cent[2][2][2].x, diff_arr[2][2][2], 1.0e-12,
                                   "verification override should populate the linear diffusivity field"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Cent, &cent));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Diffusivity, &diff_arr));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->DiffusivityGradient, &grad_arr));
    PetscCall(PicurvAssertRealNear(slope_x / user->IM, grad_arr[2][2][2].x, 1.0e-12,
                                   "linear verification diffusivity should yield the current finite-difference x gradient"));
    PetscCall(PicurvAssertRealNear(0.0, grad_arr[2][2][2].y, 1.0e-12,
                                   "linear verification diffusivity should keep y gradient zero"));
    PetscCall(PicurvAssertRealNear(0.0, grad_arr[2][2][2].z, 1.0e-12,
                                   "linear verification diffusivity should keep z gradient zero"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->DiffusivityGradient, &grad_arr));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that the diffusivity gradient fills its periodic dummy cells.
 * @details A particle within half a cell of a periodic seam interpolates across it, so the
 *          dummy cells on each side must hold the gradient of the cell they image.
 */
static PetscErrorCode TestDiffusivityGradientFillsPeriodicDummyCells(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscReal ***diff = NULL;
    Cmpnts ***grad = NULL;
    const FieldId fields[] = {FIELD_ID_DIFFUSIVITY};

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContextsWithPeriodicity(&simCtx, &user, 8, 6, 6, PETSC_TRUE, PETSC_FALSE, PETSC_FALSE));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = PERIODIC;
    user->boundary_faces[BC_FACE_POS_X].mathematical_type = PERIODIC;
    const DMDALocalInfo info = user->info;
    PetscCall(DMDAVecGetArray(user->da, user->Diffusivity, &diff));
    for (PetscInt k = info.zs; k < info.zs + info.zm; ++k)
        for (PetscInt j = info.ys; j < info.ys + info.ym; ++j)
            for (PetscInt i = info.xs; i < info.xs + info.xm; ++i) diff[k][j][i] = 1.0 + 0.1 * (PetscReal)(i * i);
    PetscCall(DMDAVecRestoreArray(user->da, user->Diffusivity, &diff));
    PetscCall(SynchronizePeriodicCellFields(user, 1, fields));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_DIFFUSIVITY));

    PetscCall(ComputeEulerianDiffusivityGradient(user));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->DiffusivityGradient, &grad));
    PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(grad[2][2][1].x) > 1.0e-6), "the first cell should carry a gradient"));
    PetscCall(PicurvAssertRealNear(grad[2][2][info.mx - 2].x, grad[2][2][0].x, 1.0e-12,
                                   "the low dummy cell should image the last cell's gradient"));
    PetscCall(PicurvAssertRealNear(grad[2][2][1].x, grad[2][2][info.mx - 1].x, 1.0e-12,
                                   "the high dummy cell should image the first cell's gradient"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->DiffusivityGradient, &grad));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that Poisson matrix assembly produces a populated operator on a tiny Cartesian grid.
 */
static PetscErrorCode TestAssemblePoissonOperatorPopulatesRows(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscInt rows = 0, cols = 0;
    PetscInt ncols = 0;
    const PetscInt *col_idx = NULL;
    const PetscScalar *values = NULL;
    PetscInt interior_row = 0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));

    PetscCall(AssemblePoissonOperator(user));
    PetscCall(PicurvAssertBool((PetscBool)(user->A != NULL), "AssemblePoissonOperator should allocate the Poisson operator"));

    PetscCall(MatGetSize(user->A, &rows, &cols));
    PetscCall(PicurvAssertIntEqual(user->info.mx * user->info.my * user->info.mz, rows, "Poisson operator row count should match the DA node count"));
    PetscCall(PicurvAssertIntEqual(rows, cols, "Poisson operator should be square"));

    interior_row = (2 * user->info.my + 2) * user->info.mx + 2;
    PetscCall(MatGetRow(user->A, interior_row, &ncols, &col_idx, &values));
    PetscCall(PicurvAssertBool((PetscBool)(ncols > 1), "Interior Poisson row should couple to neighboring nodes"));
    PetscCall(PicurvAssertBool((PetscBool)(values != NULL), "Interior Poisson row should expose non-null coefficients"));
    PetscCall(MatRestoreRow(user->A, interior_row, &ncols, &col_idx, &values));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Fills every face metric and Jacobian of the minimal fixture with reproducible
 *        random values, so each face gradient carries all of its cross terms.
 */
static PetscErrorCode RandomizeMinimalFaceMetrics(UserCtx *user)
{
    Vec         face_metrics[9] = {user->ICsi, user->IEta, user->IZet, user->JCsi, user->JEta,
                                   user->JZet, user->KCsi, user->KEta, user->KZet};
    Vec         local_metrics[9] = {user->lICsi, user->lIEta, user->lIZet, user->lJCsi, user->lJEta,
                                    user->lJZet, user->lKCsi, user->lKEta, user->lKZet};
    Vec         jacobians[4] = {user->Aj, user->IAj, user->JAj, user->KAj};
    Vec         local_jac[4] = {user->lAj, user->lIAj, user->lJAj, user->lKAj};
    PetscRandom rnd;

    PetscFunctionBeginUser;
    PetscCall(PetscRandomCreate(PETSC_COMM_WORLD, &rnd));
    PetscCall(PetscRandomSetInterval(rnd, 0.5, 1.5));
    PetscCall(PetscRandomSetSeed(rnd, 2026));
    PetscCall(PetscRandomSeed(rnd));
    for (PetscInt v = 0; v < 9; ++v) {
        PetscCall(VecSetRandom(face_metrics[v], rnd));
        PetscCall(DMGlobalToLocalBegin(user->fda, face_metrics[v], INSERT_VALUES, local_metrics[v]));
        PetscCall(DMGlobalToLocalEnd(user->fda, face_metrics[v], INSERT_VALUES, local_metrics[v]));
    }
    for (PetscInt v = 0; v < 4; ++v) {
        PetscCall(VecSetRandom(jacobians[v], rnd));
        PetscCall(DMGlobalToLocalBegin(user->da, jacobians[v], INSERT_VALUES, local_jac[v]));
        PetscCall(DMGlobalToLocalEnd(user->da, jacobians[v], INSERT_VALUES, local_jac[v]));
    }
    PetscCall(PetscRandomDestroy(&rnd));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the operator is exactly the divergence of the projection's gradient.
 * @details With random non-orthogonal metrics and one solid cell, projecting a zero flux
 *          with a random Phi and forming the right-hand side of the result must reproduce
 *          -A Phi on every fluid row. The identity holds for any metric values only if the
 *          operator and the projection use the same face gradient, including its one-sided
 *          forms beside walls and solid cells.
 */
static PetscErrorCode TestOperatorAndProjectionShareOneFaceGradient(void)
{
    SimCtx            *simCtx = NULL;
    UserCtx           *user = NULL;
    Vec                B = NULL, APhi = NULL;
    PetscRandom        rnd;
    PetscReal       ***cell_type;
    const PetscReal ***b, ***aphi;
    PetscReal          worst = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 7, 7, 7));
    PetscCall(EnsurePoissonAndRhsVectors(user));
    simCtx->dt = 0.3;
    PetscCall(RandomizeMinimalFaceMetrics(user));

    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMDAVecGetArray(user->da, user->CellType, &cell_type));
    if (user->info.xs <= 3 && 3 < user->info.xs + user->info.xm &&
        user->info.ys <= 3 && 3 < user->info.ys + user->info.ym &&
        user->info.zs <= 3 && 3 < user->info.zs + user->info.zm) cell_type[3][3][3] = 1.0;
    PetscCall(DMDAVecRestoreArray(user->da, user->CellType, &cell_type));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));

    PetscCall(PetscRandomCreate(PETSC_COMM_WORLD, &rnd));
    PetscCall(PetscRandomSetSeed(rnd, 7));
    PetscCall(PetscRandomSeed(rnd));
    PetscCall(VecSetRandom(user->Phi, rnd));
    PetscCall(PetscRandomDestroy(&rnd));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));

    PetscCall(AssemblePoissonOperator(user));
    PetscCall(ProjectVelocity(user));
    PetscCall(VecDuplicate(user->P, &B));
    PetscCall(ComputePoissonRHS(user, B));
    PetscCall(VecDuplicate(user->Phi, &APhi));
    PetscCall(MatMult(user->A, user->Phi, APhi));

    PetscCall(DMDAVecGetArrayRead(user->da, B, &b));
    PetscCall(DMDAVecGetArrayRead(user->da, APhi, &aphi));
    PetscCall(DMDAVecGetArray(user->da, user->CellType, &cell_type));
    for (PetscInt k = PetscMax(user->info.zs, 1); k < PetscMin(user->info.zs + user->info.zm, user->info.mz - 1); k++) {
        for (PetscInt j = PetscMax(user->info.ys, 1); j < PetscMin(user->info.ys + user->info.ym, user->info.my - 1); j++) {
            for (PetscInt i = PetscMax(user->info.xs, 1); i < PetscMin(user->info.xs + user->info.xm, user->info.mx - 1); i++) {
                if (!CellIsFluid(cell_type[k][j][i])) continue;
                worst = PetscMax(worst, PetscAbsReal(b[k][j][i] + aphi[k][j][i]) / (1.0 + PetscAbsReal(aphi[k][j][i])));
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(user->da, user->CellType, &cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->da, APhi, &aphi));
    PetscCall(DMDAVecRestoreArrayRead(user->da, B, &b));
    PetscCall(PicurvAssertRealNear(0.0, worst, 1.0e-12,
                                   "the right-hand side of the projected flux should equal -A Phi on every fluid row"));

    PetscCall(VecDestroy(&APhi));
    PetscCall(VecDestroy(&B));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that projection leaves a zero pressure-correction field unchanged.
 */

static PetscErrorCode TestProjectionZeroPhiLeavesVelocityUnchanged(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Phi, 0.0));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));

    PetscCall(ProjectVelocity(user));
    PetscCall(PicurvAssertVecConstant(user->Ucont, 0.0, 1.0e-12, "ProjectVelocity should leave a zero-velocity field unchanged when Phi is zero"));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that projection applies the expected x-direction correction for a linear pressure field.
 */
static PetscErrorCode TestProjectionLinearPhiCorrectsVelocity(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscReal ***phi = NULL;
    Cmpnts ***ucont = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->dt = COEF_TIME_ACCURACY;
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMDAVecGetArray(user->da, user->Phi, &phi));
    for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; ++k) {
        for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; ++j) {
            for (PetscInt i = user->info.xs; i < user->info.xs + user->info.xm; ++i) {
                phi[k][j][i] = (PetscReal)i;
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(user->da, user->Phi, &phi));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucont, INSERT_VALUES, user->lUcont));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Phi, INSERT_VALUES, user->lPhi));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));

    PetscCall(ProjectVelocity(user));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(-1.0, ucont[2][2][2].x, 1.0e-10, "ProjectVelocity should subtract the x pressure gradient under identity metrics"));
    PetscCall(PicurvAssertRealNear(0.0, ucont[2][2][2].y, 1.0e-10, "ProjectVelocity should leave the y component unchanged for an x-only gradient"));
    PetscCall(PicurvAssertRealNear(0.0, ucont[2][2][2].z, 1.0e-10, "ProjectVelocity should leave the z component unchanged for an x-only gradient"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Adds a smooth divergent perturbation to every interior face flux.
 * @details Boundary faces are left alone, so the inflow still balances the outflow and
 *          the Neumann pressure problem stays solvable.
 */
static PetscErrorCode PerturbInteriorFaceFluxes(UserCtx *user, PetscReal amplitude)
{
    DMDALocalInfo info = user->info;
    Cmpnts ***ucont;

    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArray(user->fda, user->Ucont, &ucont));
    for (PetscInt k = PetscMax(info.zs, 1); k < PetscMin(info.zs + info.zm, info.mz - 1); k++) {
        for (PetscInt j = PetscMax(info.ys, 1); j < PetscMin(info.ys + info.ym, info.my - 1); j++) {
            for (PetscInt i = PetscMax(info.xs, 1); i < PetscMin(info.xs + info.xm, info.mx - 1); i++) {
                if (i <= info.mx - 3) ucont[k][j][i].x += amplitude * PetscSinReal(1.3 * i + 0.7 * j + 0.4 * k);
                if (j <= info.my - 3) ucont[k][j][i].y += amplitude * PetscCosReal(0.9 * i + 1.1 * j + 0.3 * k);
                if (k <= info.mz - 3) ucont[k][j][i].z += amplitude * PetscSinReal(0.5 * i + 0.8 * j + 1.7 * k);
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucont, &ucont));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCONT));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the production multigrid Poisson solve and projection remove a divergence.
 * @details Runs PoissonSolver_Multigrid through the real setup path with a three-level hierarchy,
 *          then the same UpdatePressure/ProjectVelocity pair the time loop uses, and requires
 *          the projected field to be divergence-free to the solve tolerance.
 */
static PetscErrorCode TestPoissonSolverMultigridProjectsToDivergenceFree(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    char tmpdir[PETSC_MAX_PATH_LEN];
    PetscReal before;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE,
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n"
        "-ps_ksp_rtol 1.0e-12\n-ps_ksp_atol 1.0e-14\n-ps_ksp_max_it 200\n",
        &simCtx, &user, tmpdir, sizeof(tmpdir)));
    PetscCall(PicurvAssertIntEqual(3, simCtx->usermg.mglevels, "fixture should build a three-level hierarchy"));

    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));
    PetscCall(ComputeDivergence(user));
    before = simCtx->MaxDiv;
    PetscCall(PicurvAssertBool((PetscBool)(before > 1.0e-2), "perturbation should make the field divergent"));

    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    PetscCall(UpdatePressure(user));
    PetscCall(ProjectVelocity(user));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCONT));
    PetscCall(ComputeDivergence(user));
    PetscCall(PicurvAssertBool((PetscBool)(simCtx->MaxDiv < 1.0e-9 * before),
                               "multigrid solve plus projection should leave no divergence above the solve tolerance"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the multigrid solve returns Phi without a constant, so P keeps its level.
 * @details The residual cannot see a constant in Phi, so nothing in the Krylov iteration removes
 *          one; near a steady state the iterations at the round-off floor leave one, and P += Phi
 *          adds it up. A constant in the initial guess stands in for it here: the returned Phi
 *          must still have zero mean over the interior.
 */
static PetscErrorCode TestPoissonSolverMultigridKeepsThePressureLevel(void)
{
    SimCtx    *simCtx = NULL;
    UserCtx   *user = NULL;
    char       tmpdir[PETSC_MAX_PATH_LEN];
    PetscReal  ***phi, local[2] = {0.0, 0.0}, peak;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE, "-im 17\n-jm 17\n-km 17\n-mg_level 3\n", &simCtx, &user, tmpdir, sizeof(tmpdir)));
    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));
    PetscCall(KSPSetInitialGuessNonzero(user->ksp, PETSC_TRUE));
    PetscCall(VecSet(user->Phi, 5.0));
    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));

    const DMDALocalInfo info = user->info;
    PetscCall(DMDAVecGetArrayRead(user->da, user->Phi, (void *)&phi));
    for (PetscInt k = PetscMax(info.zs, 1); k < PetscMin(info.zs + info.zm, info.mz - 1); k++)
        for (PetscInt j = PetscMax(info.ys, 1); j < PetscMin(info.ys + info.ym, info.my - 1); j++)
            for (PetscInt i = PetscMax(info.xs, 1); i < PetscMin(info.xs + info.xm, info.mx - 1); i++) {
                local[0] += phi[k][j][i];
                local[1] += 1.0;
            }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Phi, (void *)&phi));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, local, 2, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(VecNorm(user->Phi, NORM_INFINITY, &peak));
    PetscCall(PicurvAssertBool((PetscBool)(peak > 1.0e-6), "the perturbation should need a correction"));
    PetscCall(PicurvAssertRealNear(0.0, local[0] / local[1], 1.0e-12 * peak,
                                   "Phi should carry no constant over the interior"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Counts the occurrences of @p needle in a text file; a missing file counts zero.
 */
static PetscErrorCode CountFileOccurrences(const char *path, const char *needle, PetscInt *count)
{
    FILE *file;
    char  line[1024];

    PetscFunctionBeginUser;
    *count = 0;
    file = fopen(path, "r");
    if (!file) PetscFunctionReturn(0);
    while (fgets(line, sizeof(line), file)) {
        if (strstr(line, needle)) (*count)++;
    }
    fclose(file);
    PetscFunctionReturn(0);
}

/**
 * @brief Asserts that block 0's Poisson summary CSV holds exactly one row with this reason and state.
 */
static PetscErrorCode AssertPoissonSummaryRow(SimCtx *simCtx, const char *reason, const char *state)
{
    char     path[PETSC_MAX_PATH_LEN + 64], needle[128];
    PetscInt count = 0;

    PetscFunctionBeginUser;
    PetscCall(PetscSNPrintf(path, sizeof(path), "%s/Poisson_Solver_Summary_Block_0.csv", simCtx->log_dir));
    PetscCall(PetscSNPrintf(needle, sizeof(needle), ",%s,", reason));
    PetscCall(CountFileOccurrences(path, needle, &count));
    PetscCall(PicurvAssertIntEqual(1, count, "the summary CSV should record the solve's KSP reason once"));
    PetscCall(PetscSNPrintf(needle, sizeof(needle), ",%s", state));
    PetscCall(CountFileOccurrences(path, needle, &count));
    PetscCall(PicurvAssertIntEqual(1, count, "the summary CSV should record whether the projection proceeded"));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the multigrid solver is built once and reused on later steps.
 * @details Two consecutive solves must use the same Krylov solver and operator, both must
 *          converge, and the convergence log must hold one header per step.
 */
static PetscErrorCode TestPoissonSolverMultigridReusesItsSolver(void)
{
    SimCtx            *simCtx = NULL;
    UserCtx           *user = NULL;
    char               tmpdir[PETSC_MAX_PATH_LEN], log_path[PETSC_MAX_PATH_LEN + 64];
    KSP                first_ksp;
    Mat                first_operator;
    KSPConvergedReason reason;
    PetscInt           headers = 0;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE,
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n"
        "-ps_ksp_rtol 1.0e-12\n-ps_ksp_atol 1.0e-14\n-ps_ksp_max_it 200\n",
        &simCtx, &user, tmpdir, sizeof(tmpdir)));

    simCtx->step = simCtx->StartStep + 1;
    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));
    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    first_ksp = user->ksp;
    first_operator = user->A;
    PetscCall(PicurvAssertBool((PetscBool)(first_ksp != NULL), "the first solve should build and keep the solver"));
    PetscCall(KSPGetConvergedReason(user->ksp, &reason));
    PetscCall(PicurvAssertBool((PetscBool)(reason > 0), "the first solve should converge"));

    simCtx->step++;
    PetscCall(PerturbInteriorFaceFluxes(user, 0.1));
    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    PetscCall(PicurvAssertBool((PetscBool)(user->ksp == first_ksp), "the second solve should reuse the solver"));
    PetscCall(PicurvAssertBool((PetscBool)(user->A == first_operator), "the second solve should reuse the operator"));
    PetscCall(KSPGetConvergedReason(user->ksp, &reason));
    PetscCall(PicurvAssertBool((PetscBool)(reason > 0), "the reused solver should converge"));

    PetscCall(PetscSNPrintf(log_path, sizeof(log_path), "%s/Poisson_Solver_Convergence_History_Block_0.csv", simCtx->log_dir));
    PetscCall(CountFileOccurrences(log_path, "step,block,iter,", &headers));
    PetscCall(PicurvAssertIntEqual(1, headers, "the convergence CSV should carry its header once"));
    PetscCall(CountFileOccurrences(log_path, ",0,0,", &headers));
    PetscCall(PicurvAssertIntEqual(2, headers, "the convergence CSV should hold an iteration-0 row per solve"));
    PetscCall(PetscSNPrintf(log_path, sizeof(log_path), "%s/Poisson_Solver_Summary_Block_0.csv", simCtx->log_dir));
    PetscCall(CountFileOccurrences(log_path, "step,block,reason,reason_code,", &headers));
    PetscCall(PicurvAssertIntEqual(1, headers, "the summary CSV should carry its header once"));
    PetscCall(CountFileOccurrences(log_path, ",projected", &headers));
    PetscCall(PicurvAssertIntEqual(2, headers, "the summary CSV should hold one projected row per converged solve"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that unequal pre- and post-smoothing counts give two distinct smoothers.
 * @details With pre_sweeps 1 and post_sweeps 3 every smoothed level must run one sweep
 *          before the coarse correction and three after it, the post-smoother must keep the
 *          configured smoother type, and the solve must still remove the divergence. With
 *          equal counts the shared smoother runs the configured sweeps.
 */
static PetscErrorCode TestPoissonSolverMultigridHonoursDistinctSweeps(void)
{
    const char *const configurations[2] = {
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n-mg_pre_it 1\n-mg_post_it 3\n"
        "-ps_mg_levels_1_ksp_type richardson\n-ps_mg_levels_2_ksp_type richardson\n"
        "-ps_ksp_rtol 1.0e-12\n-ps_ksp_atol 1.0e-14\n-ps_ksp_max_it 200\n",
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n-mg_pre_it 2\n-mg_post_it 2\n",
    };

    PetscFunctionBeginUser;
    for (PetscInt c = 0; c < 2; c++) {
        SimCtx   *simCtx = NULL;
        UserCtx  *user = NULL;
        char      tmpdir[PETSC_MAX_PATH_LEN];
        PC        pc;
        PetscReal before;

        PetscCall(PicurvBuildTinyRuntimeContextWithOptions(NULL, PETSC_FALSE, configurations[c],
                                                           &simCtx, &user, tmpdir, sizeof(tmpdir)));
        PetscCall(PerturbInteriorFaceFluxes(user, 0.2));
        PetscCall(ComputeDivergence(user));
        before = simCtx->MaxDiv;
        PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
        PetscCall(KSPGetPC(user->ksp, &pc));

        for (PetscInt l = 1; l < simCtx->usermg.mglevels; l++) {
            KSP       pre_smoother, post_smoother;
            PetscInt  pre_its, post_its;
            PetscBool is_richardson;

            PetscCall(PCMGGetSmootherDown(pc, l, &pre_smoother));
            PetscCall(KSPGetTolerances(pre_smoother, NULL, NULL, NULL, &pre_its));
            if (c == 0) {
                PetscCall(PCMGGetSmootherUp(pc, l, &post_smoother));
                PetscCall(KSPGetTolerances(post_smoother, NULL, NULL, NULL, &post_its));
                PetscCall(PicurvAssertBool((PetscBool)(pre_smoother != post_smoother), "unequal sweeps should give a separate post-smoother"));
                PetscCall(PicurvAssertIntEqual(1, pre_its, "pre-smoothing should run pre_sweeps iterations"));
                PetscCall(PicurvAssertIntEqual(3, post_its, "post-smoothing should run post_sweeps iterations"));
                PetscCall(PetscObjectTypeCompare((PetscObject)post_smoother, KSPRICHARDSON, &is_richardson));
                PetscCall(PicurvAssertBool(is_richardson, "the post-smoother should keep the configured smoother type"));
            } else {
                /* PCMGGetSmootherUp() would itself split a shared smoother, so only the
                   shared one is inspected here. */
                PetscCall(PicurvAssertIntEqual(2, pre_its, "the shared smoother should run the configured sweeps"));
            }
        }

        if (c == 0) {
            PetscCall(UpdatePressure(user));
            PetscCall(ProjectVelocity(user));
            PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCONT));
            PetscCall(ComputeDivergence(user));
            PetscCall(PicurvAssertBool((PetscBool)(simCtx->MaxDiv < 1.0e-9 * before),
                                       "the solve with distinct sweeps should still remove the divergence"));
        }
        PetscCall(PicurvDestroyRuntimeContext(&simCtx));
        PetscCall(PicurvRemoveTempDir(tmpdir));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Tests the null space attached to the operator.
 * @details Removing it from a constant must leave zero everywhere, and from a linear field
 *          must leave zero mean over the interior with zero dummy layers.
 */
static PetscErrorCode TestPoissonNullSpaceRemovesTheInteriorMean(void)
{
    SimCtx       *simCtx = NULL;
    UserCtx      *user = NULL;
    char          tmpdir[PETSC_MAX_PATH_LEN];
    MatNullSpace  nullsp = NULL;
    Vec           x = NULL;
    PetscReal  ***xa, norm, sum;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE, "-im 9\n-jm 9\n-km 9\n-mg_level 2\n", &simCtx, &user, tmpdir, sizeof(tmpdir)));
    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    PetscCall(MatGetNullSpace(user->A, &nullsp));
    PetscCall(PicurvAssertBool((PetscBool)(nullsp != NULL), "the operator should carry the Neumann null space"));

    PetscCall(VecDuplicate(user->Phi, &x));
    PetscCall(VecSet(x, 3.0));
    PetscCall(MatNullSpaceRemove(nullsp, x));
    PetscCall(VecNorm(x, NORM_INFINITY, &norm));
    PetscCall(PicurvAssertRealNear(0.0, norm, 1.0e-12, "removing the null space should annihilate a constant"));

    PetscCall(DMDAVecGetArray(user->da, x, &xa));
    for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; k++)
        for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; j++)
            for (PetscInt i = user->info.xs; i < user->info.xs + user->info.xm; i++) xa[k][j][i] = (PetscReal)i;
    PetscCall(DMDAVecRestoreArray(user->da, x, &xa));
    PetscCall(MatNullSpaceRemove(nullsp, x));
    PetscCall(VecSum(x, &sum));
    PetscCall(PicurvAssertRealNear(0.0, sum, 1.0e-10, "the interior mean should vanish"));
    PetscCall(DMDAVecGetArray(user->da, x, &xa));
    if (user->info.xs == 0) PetscCall(PicurvAssertRealNear(0.0, xa[user->info.zs][user->info.ys][0], 1.0e-14, "dummy layers should be zero"));
    PetscCall(DMDAVecRestoreArray(user->da, x, &xa));

    PetscCall(VecDestroy(&x));
    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that an over-coarsened hierarchy stops the run at the Poisson solve.
 * @details Three levels on a 9-node grid leave a coarse operator the preconditioner cannot
 *          factor. The solve must return PETSC_ERR_NOT_CONVERGED rather than hand an
 *          unsolved Phi to the projection.
 */
static PetscErrorCode TestPoissonSolverMultigridRefusesAnOvercoarsenedHierarchy(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    char tmpdir[PETSC_MAX_PATH_LEN];
    PetscErrorCode solve_error;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE,
        "-im 9\n-jm 9\n-km 9\n-mg_level 3\n"
        /* The shipped profiles solve the coarse level with a replicated direct factor. */
        "-ps_ksp_type fgmres\n-ps_pc_type mg\n"
        "-ps_mg_coarse_ksp_type preonly\n-ps_mg_coarse_pc_type redundant\n",
        &simCtx, &user, tmpdir, sizeof(tmpdir)));
    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));

    PetscCall(PetscPushErrorHandler(PetscReturnErrorHandler, NULL));
    solve_error = PoissonSolver_Multigrid(&simCtx->usermg);
    PetscCall(PetscPopErrorHandler());
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_NOT_CONVERGED, (PetscInt)solve_error,
                                   "an unfactorable coarse level should stop the solve, not reach the projection"));
    PetscCall(AssertPoissonSummaryRow(simCtx, "DIVERGED_PC_FAILED", "stopped"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that a residual growing past divtol stops the run at the Poisson solve.
 * @details A divergence tolerance below one makes the first residual check report
 *          KSP_DIVERGED_DTOL. Every negative reason other than DIVERGED_ITS leaves Phi
 *          untrustworthy, so the solve must return PETSC_ERR_NOT_CONVERGED and record the
 *          reason as a stopped row in the summary CSV.
 */
static PetscErrorCode TestPoissonSolverMultigridStopsOnDivergedDtol(void)
{
    SimCtx        *simCtx = NULL;
    UserCtx       *user = NULL;
    char           tmpdir[PETSC_MAX_PATH_LEN];
    PetscErrorCode solve_error;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE,
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n"
        "-ps_ksp_rtol 1.0e-14\n-ps_ksp_atol 1.0e-30\n-ps_ksp_divtol 1.0e-6\n-ps_ksp_max_it 50\n",
        &simCtx, &user, tmpdir, sizeof(tmpdir)));
    simCtx->step = simCtx->StartStep + 1;
    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));

    PetscCall(PetscPushErrorHandler(PetscReturnErrorHandler, NULL));
    solve_error = PoissonSolver_Multigrid(&simCtx->usermg);
    PetscCall(PetscPopErrorHandler());
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_NOT_CONVERGED, (PetscInt)solve_error,
                                   "a residual beyond divtol should stop the solve, not reach the projection"));
    PetscCall(AssertPoissonSummaryRow(simCtx, "DIVERGED_DTOL", "stopped"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that stopping at max_it is accepted and recorded (control for the stop rule).
 * @details One Krylov iteration cannot meet a 1e-14 tolerance, so the reason is
 *          KSP_DIVERGED_ITS. That is this solve's normal mode: the call must succeed and the
 *          summary row must say the projection proceeded.
 */
static PetscErrorCode TestPoissonSolverMultigridAcceptsMaxIterations(void)
{
    SimCtx            *simCtx = NULL;
    UserCtx           *user = NULL;
    char               tmpdir[PETSC_MAX_PATH_LEN];
    KSPConvergedReason reason;

    PetscFunctionBeginUser;
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(
        NULL, PETSC_FALSE,
        "-im 17\n-jm 17\n-km 17\n-mg_level 3\n"
        "-ps_ksp_rtol 1.0e-14\n-ps_ksp_atol 1.0e-30\n-ps_ksp_max_it 1\n",
        &simCtx, &user, tmpdir, sizeof(tmpdir)));
    simCtx->step = simCtx->StartStep + 1;
    PetscCall(PerturbInteriorFaceFluxes(user, 0.2));

    PetscCall(PoissonSolver_Multigrid(&simCtx->usermg));
    PetscCall(KSPGetConvergedReason(user->ksp, &reason));
    PetscCall(PicurvAssertIntEqual((PetscInt)KSP_DIVERGED_ITS, (PetscInt)reason, "one iteration should stop at max_it"));
    PetscCall(AssertPoissonSummaryRow(simCtx, "DIVERGED_ITS", "projected"));

    PetscCall(PicurvDestroyRuntimeContext(&simCtx));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Runs the unit-poisson-rhs PETSc test binary.
 */

int main(int argc, char **argv)
{
    PetscErrorCode ierr;
    const PicurvTestCase cases[] = {
        {"update-pressure-adds-phi", TestUpdatePressureAddsPhi},
        {"poisson-rhs-zero-divergence", TestPoissonRHSZeroDivergence},
        {"compute-body-forces-dispatcher", TestComputeBodyForcesDispatcher},
        {"compute-eulerian-diffusivity-molecular-only", TestComputeEulerianDiffusivityMolecularOnly},
        {"convection-zero-field", TestConvectionZeroField},
        {"convection-uniform-flow-beside-walls-and-outlet", TestConvectionUniformFlowBesideWallsAndOutlet},
        {"viscous-uniform-field", TestViscousUniformField},
        {"clark-gradient-model-scales-with-filter-width-squared", TestClarkGradientModelScalesWithFilterWidthSquared},
        {"compute-rhs-zero-field-no-forcing", TestComputeRHSZeroFieldNoForcing},
        {"viscous-wall-modelled-face-carries-the-stored-stress", TestViscousWallModelledFaceCarriesTheStoredStress},
        {"compute-eulerian-diffusivity-gradient-constant-field", TestComputeEulerianDiffusivityGradientConstantField},
        {"compute-eulerian-diffusivity-verification-linear-x", TestComputeEulerianDiffusivityVerificationLinearX},
        {"diffusivity-gradient-fills-periodic-dummy-cells", TestDiffusivityGradientFillsPeriodicDummyCells},
        {"assemble-poisson-operator-populates-rows", TestAssemblePoissonOperatorPopulatesRows},
        {"operator-and-projection-share-one-face-gradient", TestOperatorAndProjectionShareOneFaceGradient},
        {"projection-zero-phi-leaves-velocity-unchanged", TestProjectionZeroPhiLeavesVelocityUnchanged},
        {"projection-linear-phi-corrects-velocity", TestProjectionLinearPhiCorrectsVelocity},
        {"poisson-solver-multigrid-projects-to-divergence-free", TestPoissonSolverMultigridProjectsToDivergenceFree},
        {"poisson-solver-multigrid-keeps-the-pressure-level", TestPoissonSolverMultigridKeepsThePressureLevel},
        {"poisson-solver-multigrid-reuses-its-solver", TestPoissonSolverMultigridReusesItsSolver},
        {"poisson-solver-multigrid-honours-distinct-sweeps", TestPoissonSolverMultigridHonoursDistinctSweeps},
        {"poisson-null-space-removes-the-interior-mean", TestPoissonNullSpaceRemovesTheInteriorMean},
        {"poisson-solver-multigrid-refuses-an-overcoarsened-hierarchy", TestPoissonSolverMultigridRefusesAnOvercoarsenedHierarchy},
        {"poisson-solver-multigrid-stops-on-diverged-dtol", TestPoissonSolverMultigridStopsOnDivergedDtol},
        {"poisson-solver-multigrid-accepts-max-iterations", TestPoissonSolverMultigridAcceptsMaxIterations},
    };

    ierr = PetscInitialize(&argc, &argv, NULL, "PICurv Poisson/RHS tests");
    if (ierr) {
        return (int)ierr;
    }

    ierr = PicurvRunTests("unit-poisson-rhs", cases, sizeof(cases) / sizeof(cases[0]));
    if (ierr) {
        PetscFinalize();
        return (int)ierr;
    }

    ierr = PetscFinalize();
    return (int)ierr;
}

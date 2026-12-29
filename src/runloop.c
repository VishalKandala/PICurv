/**
 * @file runloop.c
 * @brief Test program for DMSwarm interpolation using the fdf-curvIB method.
 * Provides the setup to start any simulation with DMSwarm and DMDAs.
 **/

#include <signal.h>

#include "runloop.h"
#include "statistics_window.h"
#include "verification_sources.h"
#include "ParticleInitialConditions.h"

static volatile sig_atomic_t g_runtime_shutdown_signal = 0;
static PetscBool             g_runtime_shutdown_auto_requested = PETSC_FALSE;

/**
 * @brief Record receipt of a termination signal for safe handling by the run loop.
 */
static void RuntimeShutdownSignalHandler(int signum)
{
    if (g_runtime_shutdown_signal == 0) {
        g_runtime_shutdown_signal = signum;
    }
}

/**
 * @brief Request a controlled shutdown because the estimated walltime margin is exhausted.
 */
static void RuntimeRequestAutoWalltimeGuard(void)
{
    PROFILE_HELPER_BEGIN;
    if (g_runtime_shutdown_signal == 0) {
        g_runtime_shutdown_auto_requested = PETSC_TRUE;
    }
    PROFILE_HELPER_END;
}

/**
 * @brief Report whether a signal or walltime guard has requested run-loop shutdown.
 */
static PetscBool RuntimeShutdownRequested(void)
{
    PROFILE_HELPER_BEGIN;
    const PetscBool requested = (PetscBool)(g_runtime_shutdown_signal != 0 || g_runtime_shutdown_auto_requested);
    PROFILE_HELPER_END;
    return requested;
}

/**
 * @brief Makes the Eulerian particle averages consistent with the particles before step 1.
 * @details The first step's particle update relaxes each particle toward the scattered
 *          Eulerian mean, and its own scatter comes only after that update. So whatever
 *          the particles hold at setup - an initial condition, a loaded state, or the
 *          verification profile - must be scattered here, or step 1 relaxes toward a mean
 *          that never saw it. The verification profile, when active, is applied first.
 *          Local to this translation unit.
 */
static PetscErrorCode RefreshScatteredParticleState(UserCtx *user)
{
    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    if (!user) { PROFILE_FUNCTION_END; PetscFunctionReturn(0); }
    if (VerificationScalarOverrideActive(user->simCtx)) {
        PetscCall(ApplyVerificationScalarOverrideToParticles(user));
    }
    PetscCall(ScatterAllParticleFieldsToEulerFields(user));
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Agree across ranks on whether to stop, and on why.
 * @details A forwarded signal reaches the ranks at slightly different times, and the walltime
 *          guard reads each rank's own clock. A rank that stopped alone would enter the
 *          collective termination output while the others entered the next step's solves, so
 *          the loop stops on every rank or on none; every rank then reports the same reason.
 * @param[out] requested Whether any rank has a shutdown request.
 * @return PetscErrorCode 0 on success.
 */
static PetscErrorCode RuntimeShutdownSynchronize(PetscBool *requested)
{
    int local[2] = {(int)g_runtime_shutdown_signal, g_runtime_shutdown_auto_requested ? 1 : 0};
    int global[2] = {0, 0};

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCallMPI(MPI_Allreduce(local, global, 2, MPI_INT, MPI_MAX, PETSC_COMM_WORLD));
    if (global[0] != 0 && g_runtime_shutdown_signal == 0) g_runtime_shutdown_signal = global[0];
    if (global[1] != 0) g_runtime_shutdown_auto_requested = PETSC_TRUE;
    *requested = (PetscBool)(global[0] != 0 || global[1] != 0);
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Translate a recorded termination signal into a user-facing signal name.
 */
static const char *RuntimeShutdownSignalName(PetscInt signum)
{
    PROFILE_HELPER_BEGIN;
    switch (signum) {
#ifdef SIGTERM
        case SIGTERM: PROFILE_HELPER_END; return "SIGTERM";
#endif
#ifdef SIGUSR1
        case SIGUSR1: PROFILE_HELPER_END; return "SIGUSR1";
#endif
#ifdef SIGINT
        case SIGINT: PROFILE_HELPER_END; return "SIGINT";
#endif
        default: PROFILE_HELPER_END; return "UNKNOWN";
    }
    PROFILE_HELPER_END;
}

/**
 * @brief Translate the current shutdown reason into a user-facing diagnostic label.
 */
static const char *RuntimeShutdownReasonName(void)
{
    PROFILE_HELPER_BEGIN;
    if (g_runtime_shutdown_signal != 0) {
        PROFILE_HELPER_END;
        return RuntimeShutdownSignalName((PetscInt)g_runtime_shutdown_signal);
    }
    if (g_runtime_shutdown_auto_requested) {
        PROFILE_HELPER_END;
        return "AUTO_WALLTIME_GUARD";
    }
    PROFILE_HELPER_END;
    return "NONE";
}

/**
 * @brief Install the process signal handler used to request graceful simulation shutdown.
 */
static PetscErrorCode RegisterRuntimeSignalHandler(int signum)
{
    struct sigaction action;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    memset(&action, 0, sizeof(action));
    action.sa_handler = RuntimeShutdownSignalHandler;

    if (sigemptyset(&action.sa_mask) != 0) {
        SETERRQ(PETSC_COMM_SELF, PETSC_ERR_SYS, "sigemptyset failed for signal %d.", signum);
    }

    if (sigaction(signum, &action, NULL) != 0) {
        SETERRQ(PETSC_COMM_SELF, PETSC_ERR_SYS, "sigaction failed for signal %d.", signum);
    }

    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref InitializeRuntimeSignalHandlers().
 * @details Full API contract (arguments, ownership, side effects) is documented with
 *          the matching public header declaration.
 * @see InitializeRuntimeSignalHandlers()
 */
PetscErrorCode InitializeRuntimeSignalHandlers(void)
{
    PetscErrorCode ierr;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    g_runtime_shutdown_signal = 0;
    g_runtime_shutdown_auto_requested = PETSC_FALSE;

#ifdef SIGTERM
    ierr = RegisterRuntimeSignalHandler(SIGTERM); CHKERRQ(ierr);
#endif
#ifdef SIGUSR1
    ierr = RegisterRuntimeSignalHandler(SIGUSR1); CHKERRQ(ierr);
#endif
#ifdef SIGINT
    ierr = RegisterRuntimeSignalHandler(SIGINT); CHKERRQ(ierr);
#endif

    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref RuntimeWalltimeGuardUpdateEWMA().
 * @details Full API contract (arguments, ownership, side effects) is documented with
 *          the matching public header declaration.
 * @see RuntimeWalltimeGuardUpdateEWMA()
 */
PetscReal RuntimeWalltimeGuardUpdateEWMA(PetscBool has_previous, PetscReal previous_ewma_seconds, PetscReal latest_step_seconds, PetscReal alpha)
{
    PROFILE_HELPER_BEGIN;
    if (!has_previous) { PROFILE_HELPER_END; return latest_step_seconds; }
    const PetscReal ewma = alpha * latest_step_seconds + (1.0 - alpha) * previous_ewma_seconds;
    PROFILE_HELPER_END;
    return ewma;
}

/**
 * @brief Implementation of \ref RuntimeWalltimeGuardConservativeEstimate().
 * @details Full API contract (arguments, ownership, side effects) is documented with
 *          the matching public header declaration.
 * @see RuntimeWalltimeGuardConservativeEstimate()
 */
PetscReal RuntimeWalltimeGuardConservativeEstimate(PetscReal warmup_average_seconds, PetscReal ewma_seconds, PetscReal latest_step_seconds)
{
    PROFILE_HELPER_BEGIN;
    const PetscReal estimate = PetscMax(warmup_average_seconds, PetscMax(ewma_seconds, latest_step_seconds));
    PROFILE_HELPER_END;
    return estimate;
}

/**
 * @brief Implementation of \ref RuntimeWalltimeGuardRequiredHeadroom().
 * @details Full API contract (arguments, ownership, side effects) is documented with
 *          the matching public header declaration.
 * @see RuntimeWalltimeGuardRequiredHeadroom()
 */
PetscReal RuntimeWalltimeGuardRequiredHeadroom(PetscReal min_seconds, PetscReal multiplier, PetscReal conservative_estimate_seconds, PetscReal checkpoint_write_seconds)
{
    PROFILE_HELPER_BEGIN;
    /* The shutdown write follows whatever step allowance is left, so its reserve is added
     * outside the floor: a floor sized for steps does not also cover a minutes-long write. */
    const PetscReal write_reserve = PICURV_WALLTIME_GUARD_WRITE_MARGIN * PetscMax(checkpoint_write_seconds, 0.0);
    const PetscReal headroom = PetscMax(min_seconds, multiplier * conservative_estimate_seconds) + write_reserve;
    PROFILE_HELPER_END;
    return headroom;
}

/**
 * @brief Implementation of \ref RuntimeWalltimeGuardShouldTrigger().
 * @details Full API contract (arguments, ownership, side effects) is documented with
 *          the matching public header declaration.
 * @see RuntimeWalltimeGuardShouldTrigger()
 */
PetscBool RuntimeWalltimeGuardShouldTrigger(PetscInt completed_steps, PetscInt warmup_steps, PetscReal remaining_seconds, PetscReal min_seconds, PetscReal multiplier, PetscReal warmup_average_seconds, PetscReal ewma_seconds, PetscReal latest_step_seconds, PetscReal checkpoint_write_seconds, PetscReal *required_headroom_seconds_out)
{
    PROFILE_HELPER_BEGIN;
    PetscReal conservative_estimate = 0.0;
    PetscReal required_headroom     = 0.0;

    if (required_headroom_seconds_out) *required_headroom_seconds_out = 0.0;
    if (completed_steps < warmup_steps) { PROFILE_HELPER_END; return PETSC_FALSE; }

    conservative_estimate = RuntimeWalltimeGuardConservativeEstimate(warmup_average_seconds, ewma_seconds, latest_step_seconds);
    required_headroom     = RuntimeWalltimeGuardRequiredHeadroom(min_seconds, multiplier, conservative_estimate, checkpoint_write_seconds);
    if (required_headroom_seconds_out) *required_headroom_seconds_out = required_headroom;
    PROFILE_HELPER_END;
    return (PetscBool)(remaining_seconds <= required_headroom);
}

/**
 * @brief Estimate the remaining scheduler walltime after reserving the configured shutdown margin.
 */
static PetscReal RuntimeWalltimeGuardRemainingSeconds(const SimCtx *simCtx)
{
    PROFILE_HELPER_BEGIN;
    time_t now = time(NULL);

    if (now == (time_t)-1) { PROFILE_HELPER_END; return -1.0; }
    PROFILE_HELPER_END;
    return simCtx->walltimeGuardLimitSeconds - ((PetscReal)now - simCtx->walltimeGuardJobStartEpochSeconds);
}

/**
 * @brief Update the timestep-duration estimate used by the automatic walltime guard.
 */
static void UpdateRuntimeWalltimeGuardEstimator(SimCtx *simCtx, PetscReal completed_step_seconds)
{
    PROFILE_HELPER_BEGIN;
    simCtx->walltimeGuardCompletedSteps++;
    simCtx->walltimeGuardLatestStepSeconds = completed_step_seconds;

    if (simCtx->walltimeGuardCompletedSteps <= simCtx->walltimeGuardWarmupSteps) {
        simCtx->walltimeGuardWarmupTotalSeconds += completed_step_seconds;
        if (simCtx->walltimeGuardCompletedSteps == simCtx->walltimeGuardWarmupSteps) {
            simCtx->walltimeGuardWarmupAverageSeconds = simCtx->walltimeGuardWarmupTotalSeconds / (PetscReal)simCtx->walltimeGuardWarmupSteps;
            simCtx->walltimeGuardEWMASeconds          = simCtx->walltimeGuardWarmupAverageSeconds;
            simCtx->walltimeGuardHasEWMA             = PETSC_TRUE;
        }
        PROFILE_HELPER_END;
        return;
    }

    simCtx->walltimeGuardEWMASeconds = RuntimeWalltimeGuardUpdateEWMA(
        simCtx->walltimeGuardHasEWMA,
        simCtx->walltimeGuardEWMASeconds,
        completed_step_seconds,
        simCtx->walltimeGuardEstimatorAlpha
    );
    simCtx->walltimeGuardHasEWMA = PETSC_TRUE;
    PROFILE_HELPER_END;
}

/**
 * @brief Request graceful shutdown when another timestep would exceed the walltime budget.
 */
static PetscErrorCode MaybeRequestRuntimeWalltimeGuardShutdown(SimCtx *simCtx, const char *checkpoint_name)
{
    PetscReal remaining_seconds = 0.0;
    PetscReal required_headroom = 0.0;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    if (!simCtx->walltimeGuardActive || RuntimeShutdownRequested()) { PROFILE_FUNCTION_END; PetscFunctionReturn(0); }

    remaining_seconds = RuntimeWalltimeGuardRemainingSeconds(simCtx);
    if (!RuntimeWalltimeGuardShouldTrigger(
            simCtx->walltimeGuardCompletedSteps,
            simCtx->walltimeGuardWarmupSteps,
            remaining_seconds,
            simCtx->walltimeGuardMinSeconds,
            simCtx->walltimeGuardMultiplier,
            simCtx->walltimeGuardWarmupAverageSeconds,
            simCtx->walltimeGuardEWMASeconds,
            simCtx->walltimeGuardLatestStepSeconds,
            simCtx->lastCheckpointWriteSeconds,
            &required_headroom)) {
        PROFILE_FUNCTION_END;
        PetscFunctionReturn(0);
    }

    RuntimeRequestAutoWalltimeGuard();
    LOG_ALLOW(
        GLOBAL,
        LOG_WARNING,
        "[T=%.4f, Step=%" PetscInt_FMT "] AUTO_WALLTIME_GUARD requested at %s: remaining walltime %.1f s <= required headroom %.1f s "
        "(warmup avg %.1f s, ewma %.1f s, latest %.1f s, last checkpoint write %.1f s x %.1f reserved).\n",
        simCtx->ti,
        simCtx->step,
        checkpoint_name,
        (double)remaining_seconds,
        (double)required_headroom,
        (double)simCtx->walltimeGuardWarmupAverageSeconds,
        (double)simCtx->walltimeGuardEWMASeconds,
        (double)simCtx->walltimeGuardLatestStepSeconds,
        (double)simCtx->lastCheckpointWriteSeconds,
        (double)PICURV_WALLTIME_GUARD_WRITE_MARGIN
    );

    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Write restart-safe output when a controlled shutdown interrupts the run loop.
 */
static PetscErrorCode WriteForcedTerminationOutput(SimCtx *simCtx, UserCtx *user, const char *phase)
{
    PetscErrorCode ierr;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;

    ierr = RuntimeMemoryLogSample(simCtx, simCtx->step, "Shutdown", RuntimeShutdownReasonName()); CHKERRQ(ierr);

    LOG(GLOBAL, LOG_WARNING,
        "[T=%.4f, Step=%" PetscInt_FMT "] Shutdown requested by %s during %s. Writing final output outside the normal cadence before exiting.\n",
        simCtx->ti, simCtx->step, RuntimeShutdownReasonName(), phase);

    ierr = WriteCheckpointBundle(simCtx, "signal"); CHKERRQ(ierr);

    if (IsParticleConsoleSnapshotEnabled(simCtx)) {
        ierr = EmitParticleConsoleSnapshot(user, simCtx, simCtx->step); CHKERRQ(ierr);
    }

    ierr = MPI_Barrier(PETSC_COMM_WORLD); CHKERRMPI(ierr);
    fflush(stdout);

    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref UpdateSolverHistoryVectors().
 * @see UpdateSolverHistoryVectors()
 */
PetscErrorCode UpdateSolverHistoryVectors(UserCtx *user, PetscBool preserve_previous_state)
{
    PetscErrorCode ierr;
    SimCtx         *simCtx = user->simCtx; // Access global settings if needed

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d, Block %" PetscInt_FMT ": Updating solver history vectors.\n",
              simCtx->rank, user->_this);

    // --- Primary Contravariant Velocity History ---
    // The order is critical here.
    // 1. Move n-1 into n-2 during normal advancement. A restored checkpoint
    // already supplied the authoritative n-1 state in Ucont_rm1.
    if (!preserve_previous_state) {
        ierr = VecCopy(user->Ucont_o, user->Ucont_rm1); CHKERRQ(ierr);
    }
    // 2. Then, move the new n state (Ucont) to the n-1 slot (Ucont_o).
    ierr = VecCopy(user->Ucont, user->Ucont_o); CHKERRQ(ierr);

    LOG_ALLOW(LOCAL,LOG_DEBUG, "Rank %d, Block %" PetscInt_FMT ", Ucont history updated.\n",simCtx->rank,user->_this); 
    
    // --- Update History for Other Fields ---
    // These are typically only needed at the n-1 state.
    ierr = VecCopy(user->Ucat, user->Ucat_o); CHKERRQ(ierr);
    ierr = VecCopy(user->P, user->P_o); CHKERRQ(ierr);
    LOG_ALLOW(LOCAL,LOG_DEBUG, "Rank %d, Block %" PetscInt_FMT ", Ucat & P  history updated.\n",simCtx->rank,user->_this); 
    
    if (simCtx->immersed) {
        ierr = VecCopy(user->Nvert, user->Nvert_o); CHKERRQ(ierr);
    }

    // --- Synchronize Local Ghost Regions for the new history vectors ---
    // This is essential so that stencils in the next time step's calculations
    // have correct values from neighboring processes.
    ierr = UpdateLocalGhosts(user, FIELD_ID_UCONT_O); CHKERRQ(ierr);
    ierr = UpdateLocalGhosts(user, FIELD_ID_UCONT_RM1); CHKERRQ(ierr);
    
    if (simCtx->immersed) {
        ierr = UpdateLocalGhosts(user, FIELD_ID_NVERT_O); CHKERRQ(ierr);
    }
    
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Settles the block's particles and removes those that end without a host cell.
 * @details Every particle left in the swarm has a valid host cell and owner afterwards, which the
 *          interpolation and scatter that follow rely on. Lost and exited particles are counted in the
 *          per-step and cumulative totals. Collective. Local to this translation unit.
 * @param[in,out] user Block whose particles are settled.
 * @return PetscErrorCode 0 on success.
 */
static PetscErrorCode SettleParticles(UserCtx *user)
{
    SimCtx   *simCtx = user->simCtx;
    PetscInt  removed_local_lost = 0;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(LocateAllParticlesInGrid(user, simCtx->bboxlist));
    PetscCall(CheckAndRemoveLostParticles(user, &removed_local_lost, &simCtx->particlesLostLastStep,
                                          &simCtx->particlesLostScalarLastStep, &simCtx->particlesExitedLastStep,
                                          &simCtx->particlesExitedScalarLastStep));
    simCtx->particlesLostCumulative += simCtx->particlesLostLastStep;
    simCtx->particlesExitedCumulative += simCtx->particlesExitedLastStep;
    if (simCtx->particlesLostLastStep > 0) {
        LOG_ALLOW(GLOBAL, LOG_WARNING, "Removed %" PetscInt_FMT " particles whose search failed (LOST) at step %" PetscInt_FMT ".\n",
                  simCtx->particlesLostLastStep, simCtx->step);
    }
    if (simCtx->particlesExitedLastStep > 0) {
        LOG_ALLOW(GLOBAL, LOG_INFO, "Removed %" PetscInt_FMT " particles that left the domain at step %" PetscInt_FMT ".\n",
                  simCtx->particlesExitedLastStep, simCtx->step);
    }
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref PerformInitializedParticleSetup().
 * @see PerformInitializedParticleSetup()
 */
PetscErrorCode PerformInitializedParticleSetup(SimCtx *simCtx)
{
    PetscErrorCode ierr;
    // --- Get pointers from SimCtx instead of passing them as arguments ---
    UserCtx     *user     = simCtx->usermg.mgctx[simCtx->usermg.mglevels-1].user;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    
    LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Performing initial particle setup procedures.\n", simCtx->ti, simCtx->step);

    // --- 0. Loop over all blocks to compute Eulerian diffusivity.
    for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
        ierr = ComputeEulerianDiffusivity(&user[bi]); CHKERRQ(ierr);
        ierr = ComputeEulerianDiffusivityGradient(&user[bi]); CHKERRQ(ierr);
    }

    // --- 1. Initial Particle Settlement (Location and Migration) ---
    // Seeding records each particle's cell where it knows it; particles whose cell another rank
    // owns (a point source) go straight to that owner first, as restarted particles do.
    LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Initial Settlement: Locating and migrating all particles...\n", simCtx->ti, simCtx->step);
    ierr = MigrateRestartParticlesUsingCellID(user); CHKERRQ(ierr);
    ierr = SettleParticles(user); CHKERRQ(ierr);

    if(get_log_level() >= LOG_DEBUG && is_function_allowed(__func__)==true){
        LOG_ALLOW(GLOBAL, LOG_DEBUG, "[T=%.4f, Step=%" PetscInt_FMT "] Particle field states after Initial settlement...\n", simCtx->ti, simCtx->step);
        ierr = LOG_PARTICLE_FIELDS(user,simCtx->LoggingFrequency); CHKERRQ(ierr);
    }

    // --- 2. Configured initial particle-field values, once positions are final ---
    // Positions are final after the settlement above; the scatter below then carries the
    // values to the Eulerian mean before the first update.
    if (simCtx->particleFieldPlan) {
        PetscInt           nlocal = 0;
        ParticleFieldEvent event = {0.0, 0};

        ierr = PicurvPhysicalTime(simCtx, simCtx->ti, &event.physical_time); CHKERRQ(ierr);
        ierr = DMSwarmGetLocalSize(user->swarm, &nlocal); CHKERRQ(ierr);
        ierr = ParticleFieldPlanApply(user, simCtx->particleFieldPlan, &event, 0, nlocal); CHKERRQ(ierr);
        ierr = ParticleFieldPlanSummarize(user, simCtx->particleFieldPlan); CHKERRQ(ierr);
    }

    // --- 3. Finalize State for t=0 ---
    LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Interpolating initial fields to settled particles.\n", simCtx->ti, simCtx->step);
    ierr = InterpolateAllFieldsToSwarm(user); CHKERRQ(ierr);
    ierr = RefreshScatteredParticleState(user); CHKERRQ(ierr);

    // --- 4. Initial History and Output ---
    // Update solver history vectors with the t=0 state before the first real step
    for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
        ierr = UpdateSolverHistoryVectors(&user[bi],
                                           (PetscBool)(simCtx->StartStep > 0 && simCtx->restartHistoryAvailable)); CHKERRQ(ierr);
    }

    {
        LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Writing initialized checkpoint.\n", simCtx->ti, simCtx->step);
        ierr = WriteCheckpointBundle(simCtx, simCtx->StartStep == 0 ? "initial" : "branch_start"); CHKERRQ(ierr);
        ierr = LOG_SCATTER_METRICS(user); CHKERRQ(ierr);
    }

    if (IsParticleConsoleSnapshotEnabled(simCtx)) {
        ierr = EmitParticleConsoleSnapshot(user, simCtx, simCtx->step); CHKERRQ(ierr);
    }

    LOG_ALLOW(GLOBAL, LOG_INFO, "--- Initial setup complete. Ready for time marching. ---\n");
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref PerformLoadedParticleSetup().
 * @see PerformLoadedParticleSetup()
 */
PetscErrorCode PerformLoadedParticleSetup(SimCtx *simCtx)
{
    PetscErrorCode ierr;
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    UserCtx     *user     = simCtx->usermg.mgctx[simCtx->usermg.mglevels-1].user;

    // --- 0. Re-compute Eulerian Diffusivity from loaded fields.
    LOG_ALLOW(GLOBAL, LOG_INFO, "Re-computing Eulerian Diffusivity from loaded fields...\n");
    for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
        ierr = ComputeEulerianDiffusivity(&user[bi]); CHKERRQ(ierr);
        ierr = ComputeEulerianDiffusivityGradient(&user[bi]); CHKERRQ(ierr);
    }

    // 0.1 This moves particles to their correct ranks immediately using the loaded Cell ID.
    LOG_ALLOW(GLOBAL, LOG_INFO, "Performing fast restart migration using preloaded Cell IDs...\n");
    ierr = MigrateRestartParticlesUsingCellID(user); CHKERRQ(ierr);

    // 1. To catch any edge cases (particles with invalid CellIDs or newcomers).
    // Because we kept the statuses, this function will now SKIP all the particles 
    // that are already on the correct rank,
    ierr = SettleParticles(user); CHKERRQ(ierr);

    if(get_log_level() >= LOG_DEBUG && is_function_allowed(__func__)){
        LOG(GLOBAL, LOG_DEBUG, "[T=%.4f, Step=%" PetscInt_FMT "] Particle field states after locating loaded particles...\n", simCtx->ti, simCtx->step);
        ierr = LOG_PARTICLE_FIELDS(user,simCtx->LoggingFrequency); CHKERRQ(ierr);
    }

    LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Interpolating initial fields to settled particles.\n", simCtx->ti, simCtx->step);

    // 2. Ensure particles have velocity from the authoritative loaded grid for consistency.
    ierr = InterpolateAllFieldsToSwarm(user); CHKERRQ(ierr);

    // 3. Update Eulerian source terms from the loaded particle data.
    ierr = RefreshScatteredParticleState(user); CHKERRQ(ierr);

    // --- 4. Initial History and Output ---
    // Update solver history vectors with the t=0 state before the first real step
    for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
        ierr = UpdateSolverHistoryVectors(&user[bi],
                                           (PetscBool)(simCtx->StartStep > 0 && simCtx->restartHistoryAvailable)); CHKERRQ(ierr);
    }

    {
        LOG_ALLOW(GLOBAL, LOG_INFO, "[T=%.4f, Step=%" PetscInt_FMT "] Writing restored checkpoint.\n", simCtx->ti, simCtx->step);
        ierr = WriteCheckpointBundle(simCtx, "branch_start"); CHKERRQ(ierr);
        ierr = LOG_SCATTER_METRICS(user); CHKERRQ(ierr);
    }

    if (IsParticleConsoleSnapshotEnabled(simCtx)) {
        ierr = EmitParticleConsoleSnapshot(user, simCtx, simCtx->step); CHKERRQ(ierr);
    }

    LOG_ALLOW(GLOBAL, LOG_INFO, "--- Initial setup complete. Ready for time marching. ---\n");
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref FinalizeRestartState().
 * @see FinalizeRestartState()
 */
PetscErrorCode FinalizeRestartState(SimCtx *simCtx)
{
    PetscErrorCode ierr;
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;

    LOG_ALLOW(GLOBAL, LOG_INFO, "--- Finalizing RESTART from state (step=%" PetscInt_FMT ", t=%.4f) ---\n", simCtx->StartStep, simCtx->ti);

    // This function only needs to handle the particle finalization logic.
    // The Eulerian state is assumed to be fully loaded and consistent at this point.
    if (ParticlesEnabled(simCtx)) {

        // Use the particle restart mode to decide the workflow.
        if (strcmp(simCtx->particleRestartMode, "load") == 0) {
            // PARTICLES WERE LOADED: The state is complete, but we must verify
            // the loaded CellIDs and build the in-memory grid-to-particle links.
            LOG_ALLOW(GLOBAL, LOG_INFO, "Particle Mode 'load': Verifying particle locations and building grid links...\n");
            ierr = PerformLoadedParticleSetup(simCtx); CHKERRQ(ierr);

        } else { // Mode must be "init"
            // PARTICLES WERE RE-INITIALIZED: They need to be fully settled and coupled
            // to the surrounding (restarted) fluid state.
            LOG_ALLOW(GLOBAL, LOG_INFO, "Particle Mode 'init': Running full initial setup for new particles in restarted flow.\n");
            ierr = PerformInitializedParticleSetup(simCtx); CHKERRQ(ierr);
        }
    } else {
        LOG_ALLOW(GLOBAL, LOG_INFO, "No particles in simulation, restart finalization is complete.\n");

        ierr = WriteCheckpointBundle(simCtx, "branch_start"); CHKERRQ(ierr);
    }

    LOG_ALLOW(GLOBAL, LOG_INFO, "--- Restart state successfully finalized. --\n");

    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref AdvanceSimulation().
 * @see AdvanceSimulation()
 */
PetscErrorCode AdvanceSimulation(SimCtx *simCtx)
{
    PetscErrorCode ierr;
    PetscReal      step_start_seconds = 0.0;
    PetscReal      step_elapsed_local = 0.0;
    PetscReal      step_elapsed_max = 0.0;
    // Get the master context from the first block. All blocks share it.
    UserCtx *user = simCtx->usermg.mgctx[simCtx->usermg.mglevels-1].user;

    // Retrieve control parameters from SimCtx for clarity
    const PetscInt  StartStep = simCtx->StartStep;
    const PetscInt  StepsToRun = simCtx->StepsToRun;
    const PetscReal dt = simCtx->dt;
    
    // Variables for particle removal statistics
    PetscBool terminated_early = PETSC_FALSE;
    PetscBool shutdown_requested = PETSC_FALSE;
    PetscInt  steps_timed = 0;          // Steps whose slowest-rank wall time is in steps_elapsed_sum
    PetscReal steps_elapsed_sum = 0.0;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    LOG_ALLOW(GLOBAL, LOG_INFO, "Starting main time-marching loop: %" PetscInt_FMT " steps from step %" PetscInt_FMT " (t=%.4f), dt=%.4f\n",
              StepsToRun, StartStep, simCtx->StartTime, dt);

    // --- Main Time-Marching Loop ---
    for (PetscInt step = StartStep; step < StartStep + StepsToRun; step++) {
        ierr = MaybeRequestRuntimeWalltimeGuardShutdown(simCtx, "pre-step checkpoint"); CHKERRQ(ierr);
        ierr = RuntimeShutdownSynchronize(&shutdown_requested); CHKERRQ(ierr);
        if (shutdown_requested) {
            ierr = WriteForcedTerminationOutput(simCtx, user, "pre-step checkpoint"); CHKERRQ(ierr);
            terminated_early = PETSC_TRUE;
            break;
        }

        step_start_seconds = MPI_Wtime();
        
        // =================================================================
        //     1. PRE-STEP SETUP
        // =================================================================
        
        // Update simulation time and step counters in the master context
        simCtx->step = step + 1;
        simCtx->ti   += simCtx->dt; //simCtx->StartTime + step * simCtx->dt;

        LOG_ALLOW(GLOBAL, LOG_INFO, "--- Advancing Step %" PetscInt_FMT " (To t=%.4f) ---\n", simCtx->step, simCtx->ti);
        

        // For particles, reset their status to prepare for the new advection/location cycle
        if (ParticlesEnabled(simCtx)) {
            LOG_ALLOW(GLOBAL, LOG_DEBUG, "Resetting all particle statuses to NEEDS_LOCATION.\n");
            ierr = ResetAllParticleStatuses(user); CHKERRQ(ierr);
        }

        // =================================================================
        //     2. EULERIAN SOLVER STEP
        // =================================================================
        if(get_log_level() >= LOG_VERBOSE && is_function_allowed(__func__)==true){
          // The grid and its metrics do not change during the run: shown on its first step only.
          if (step == StartStep) {
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_COORDINATES, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CSI, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_ETA, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_ZET, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CENT, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CENTX, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CENTY, "PreFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CENTZ, "PreFlowSolver"); CHKERRQ(ierr);
          }
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_UCAT, "PreFlowSolver"); CHKERRQ(ierr);
        }
        LOG_ALLOW(GLOBAL, LOG_INFO, "Updating Eulerian Field ...\n");
        if(strcmp(simCtx->eulerianSource,"load")==0){
            //LOAD mode: Read pre-computed fields for the current step.
            LOG_ALLOW(GLOBAL,LOG_INFO,"Eulerian Source 'load': Reading fields (t=%.4f,step=%" PetscInt_FMT ")...\n",simCtx->ti,simCtx->step);
            for(PetscInt bi = 0; bi < simCtx->block_number;bi++){
                ierr = ReadSimulationFields(&user[bi],simCtx->step); CHKERRQ(ierr);
            }
        }else if(strcmp(simCtx->eulerianSource,"analytical")==0){
            // ANALYTICAL mode: the field is the case's source, evaluated at this step's time.
            LOG_ALLOW(GLOBAL,LOG_INFO,"Eulerian Source 'analytical'. Updating Eulerian field via the Analytical Solution Engine ...\n");
            ierr = AnalyticalSolutionEngine(simCtx); CHKERRQ(ierr);
        }else if(strcmp(simCtx->eulerianSource,"solve")==0){
            // SOLVE mode:Call the refactored, high-level legacy solver. This single function
            // advances the entire multi-block fluid field from t_n to t_{n+1}.
            LOG_ALLOW(GLOBAL,LOG_INFO,"Eulerian Source 'solve'. Updating Eulerian field via Solver...\n");
            ierr = FlowSolver(simCtx); CHKERRQ(ierr);
        }
        LOG_ALLOW(GLOBAL, LOG_INFO, "Eulerian Field Updated ...\n");
        if(get_log_level() >= LOG_VERBOSE && is_function_allowed(__func__)==true){
            LOG_ALLOW(GLOBAL, LOG_VERBOSE, "Post FlowSolver field states:\n");
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_UCAT, "PostFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_P, "PostFlowSolver"); CHKERRQ(ierr);
            ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_UCONT, "PostFlowSolver"); CHKERRQ(ierr);
            /* Model fields exist only when their model is active. */
            if (simCtx->les) {
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_NU_T, "PostFlowSolver"); CHKERRQ(ierr);
            }
            if (simCtx->les == DYNAMIC_SMAGORINSKY) {
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_CS, "PostFlowSolver"); CHKERRQ(ierr);
            }
            if (simCtx->wallfunction) {
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_U_TAU, "PostFlowSolver"); CHKERRQ(ierr);
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_WALL_STRESS, "PostFlowSolver"); CHKERRQ(ierr);
            }
        }


        // =================================================================
        //     3. LAGRANGIAN PARTICLE STEP
        // =================================================================
        
        if (ParticlesEnabled(simCtx)) {
            LOG_ALLOW(GLOBAL, LOG_INFO, "Updating Lagrangian particle system...\n");
            simCtx->particlesLostLastStep = 0;
            simCtx->particlesLostScalarLastStep = 0.0;
            simCtx->particlesExitedLastStep = 0;
            simCtx->particlesExitedScalarLastStep = 0.0;

            // a. Update Eulerian Transport Properties:
            // Optimization: Only recalculate if turbulence is active (Nu_t changes).
            // For Laminar flow, the value calculated at Setup is constant.
            if (simCtx->les) {
                for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
                    ierr = ComputeEulerianDiffusivity(&user[bi]); CHKERRQ(ierr);
                    ierr = ComputeEulerianDiffusivityGradient(&user[bi]); CHKERRQ(ierr);
                }
            }

            // a.1 (Optional) Log Eulerian Diffusivity min/max and anatomy for debugging.
            if(get_log_level() >= LOG_VERBOSE && is_function_allowed(__func__)==true){
                LOG_ALLOW(GLOBAL, LOG_VERBOSE, "Updated Diffusivity Min/Max:\n");
                ierr = LOG_FIELD_MIN_MAX(&user[0], FIELD_ID_DIFFUSIVITY); CHKERRQ(ierr);
                ierr = LOG_FIELD_MIN_MAX(&user[0], FIELD_ID_DIFFUSIVITY_GRADIENT); CHKERRQ(ierr);
                //LOG_ALLOW(GLOBAL, LOG_VERBOSE, "Updated Diffusivity Anatomy:\n");
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_DIFFUSIVITY, "PostDiffusivityUpdate"); CHKERRQ(ierr);
            }
            // b. Advect particles using the velocity interpolated from the *previous* step.
            //    P(t_{n+1}) = P(t_n) + V_p(t_n) * dt
            ierr = UpdateAllParticlePositions(user); CHKERRQ(ierr);

            // b.1 Particles that entered through the inlets during this step join before the search.
            ierr = InjectParticlesAtInlets(user); CHKERRQ(ierr);

            // c. Settle all particles: find their new host cells, migrate them across ranks, and remove
            //    those whose search failed or that left the domain.
            ierr = SettleParticles(user); CHKERRQ(ierr);

            // d. Store the particles in host-cell order, so the per-particle loops below and in
            //     the next step read neighbouring grid data for consecutive particles.
            ierr = SortParticlesByCell(user->swarm); CHKERRQ(ierr);

            // e. Interpolate the NEW fluid velocity (just computed by FlowSolver) onto the
            //    particles' new positions. This gives them V_p(t_{n+1}) for the *next* advection step.
            ierr = InterpolateAllFieldsToSwarm(user); CHKERRQ(ierr);

            // f. Update the Particle Fields (e.g., temperature, concentration) if applicable.
            //    This can be extended to include reactions, growth, etc.
            ierr = UpdateAllParticleFields(user); CHKERRQ(ierr);
            
            // g. (For Two-Way Coupling) Scatter particle data back to the grid to act as a source term.
            //    The scatter recounts the particles per cell, which the metrics below also read.
            ierr = ScatterAllParticleFieldsToEulerFields(user); CHKERRQ(ierr);
            
            // h. (Optional) Calculate advanced particle metrics for logging/debugging.
            ierr = CalculateAdvancedParticleMetrics(user); CHKERRQ(ierr);
            ierr = LOG_SEARCH_METRICS(user); CHKERRQ(ierr);


            if(get_log_level() >= LOG_VERBOSE && is_function_allowed(__func__)==true){
                LOG_ALLOW(GLOBAL, LOG_VERBOSE, "Post Lagrangian update field states:\n");
                ierr = LOG_FIELD_MIN_MAX(&user[0], FIELD_ID_PSI); CHKERRQ(ierr);
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_PSI, "PostScatter"); CHKERRQ(ierr);
                ierr = LOG_FIELD_ANATOMY(&user[0], FIELD_ID_PARTICLE_COUNT, "PostScatter"); CHKERRQ(ierr);
            }
        }

        // =================================================================
        //     4. UPDATE HISTORY & I/O
        // =================================================================

        // The completed-state event feeds statistics windows before physical-solution
        // monitoring, and before history rotation replaces the state just computed.
        ierr = FieldStatisticsUpdateWindows(simCtx, simCtx->step, simCtx->ti); CHKERRQ(ierr);
        if (ShouldEmitPeriodicStatisticsConsoleSnapshot(simCtx, simCtx->step)) {
            ierr = EmitStatisticsConsoleSnapshot(user, simCtx, simCtx->step); CHKERRQ(ierr);
        }

        PetscCall(LOG_SOLUTION_CONVERGENCE(simCtx));
        
        // Copy the newly computed fields (Ucont, P, etc.) to the history vectors
        // (_o, _rm1) to prepare for the next time step.
        for (PetscInt bi = 0; bi < simCtx->block_number; bi++) {
            ierr = UpdateSolverHistoryVectors(&user[bi], PETSC_FALSE); CHKERRQ(ierr);
        }
        
        //ierr = LOG_UCAT_ANATOMY(&user[0],"Final"); CHKERRQ(ierr);
        
        // Handle periodic file output
        if (ShouldWriteDataOutput(simCtx, simCtx->step)) {
            LOG_ALLOW(GLOBAL, LOG_INFO, "Writing output for step %" PetscInt_FMT ".\n",simCtx->step);
            ierr = WriteCheckpointBundle(simCtx, "cadence"); CHKERRQ(ierr);
            if (ParticlesEnabled(simCtx)) {
                if (strcmp(simCtx->eulerianSource, "analytical") == 0 &&
                    AnalyticalFieldSupportsInterpolationError(simCtx)) {
                    LOG_INTERPOLATION_ERROR(user);
                }
                ierr = LOG_SCATTER_METRICS(user); CHKERRQ(ierr);
            }
        }

        if (ShouldEmitPeriodicParticleConsoleSnapshot(simCtx, simCtx->step)) {
            ierr = EmitParticleConsoleSnapshot(user, simCtx, simCtx->step); CHKERRQ(ierr);
        }

        ProfilingLogTimestepSummary(simCtx, simCtx->step);

        step_elapsed_local = MPI_Wtime() - step_start_seconds;
        step_elapsed_max   = step_elapsed_local;
        ierr               = MPI_Allreduce(&step_elapsed_local, &step_elapsed_max, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD); CHKERRMPI(ierr);
        steps_timed++;
        steps_elapsed_sum += step_elapsed_max;
        simCtx->lastStepWallSeconds = step_elapsed_max;
        ierr = RuntimeMemoryLogSample(simCtx, simCtx->step, "Step", "-"); CHKERRQ(ierr);

        // Update Progress Bar: the slowest rank's mean step time, and the run's lost particles.
        if(simCtx->rank == 0) {
            PrintProgressBar(step,StartStep,StepsToRun,simCtx->ti, steps_elapsed_sum / (PetscReal)steps_timed,
                             (ParticlesEnabled(simCtx)) ? simCtx->particlesLostCumulative : -1);
            if(get_log_level()>=LOG_WARNING) PetscPrintf(PETSC_COMM_SELF,"\n");
        }
        if (simCtx->walltimeGuardActive) {
            UpdateRuntimeWalltimeGuardEstimator(simCtx, step_elapsed_max);
            ierr = MaybeRequestRuntimeWalltimeGuardShutdown(simCtx, "post-step checkpoint"); CHKERRQ(ierr);
        }

        ierr = RuntimeShutdownSynchronize(&shutdown_requested); CHKERRQ(ierr);
        if (shutdown_requested) {
            ierr = WriteForcedTerminationOutput(simCtx, user, "post-step checkpoint"); CHKERRQ(ierr);
            terminated_early = PETSC_TRUE;
            break;
        }
    } // --- End of Time-Marching Loop ---

    // The last completed step's progress line is already printed. Below WARNING it ends in a
    // carriage return, so end the line before later output.
    if (simCtx->rank == 0 && StepsToRun > 0 && get_log_level() < LOG_WARNING) {
        PetscPrintf(PETSC_COMM_SELF, "\n");
        fflush(stdout);
    }

    if (terminated_early) {
        LOG_ALLOW(GLOBAL, LOG_WARNING,
                  "Time marching stopped early after %s. Final retained state is step %" PetscInt_FMT " at t=%.4f.\n",
                  RuntimeShutdownReasonName(), simCtx->step, simCtx->ti);
    } else {
        if (StepsToRun > 0) {
            ierr = WriteCheckpointBundle(simCtx, "final"); CHKERRQ(ierr);
        }
        LOG_ALLOW(GLOBAL, LOG_INFO, "Time marching completed. Final time t=%.4f.\n", simCtx->ti);
    }
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

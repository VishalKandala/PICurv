#ifndef BC_HANDLERS_H
#define BC_HANDLERS_H

#include "variables.h"
#include "logging.h"

//================================================================================
//              VALIDATORS
//================================================================================

/**
 * @brief (Private) Validates all consistency rules for a driven flow (channel/pipe) setup.
 *
 * This function enforces a strict set of rules to ensure a driven flow simulation is
 * configured correctly. It is called by the main `BoundarySystem_Validate` dispatcher.
 *
 * The validation rules are checked in a specific order:
 * 1.  Detect if any `DRIVEN_` handler is active. If not, the function returns immediately.
 * 2.  Ensure that no `INLET`, `OUTLET`, or `FARFIELD` boundary conditions exist anywhere in the
 *     domain, as they are physically incompatible with a pressure-driven flow model.
 * 3.  Verify that both faces in the driven direction are of `mathematical_type PERIODIC`.
 * 4.  Verify that both faces in the driven direction use the exact same `DRIVEN_` handler type.
 *
 * @param user The UserCtx for a single block.
 * @return PetscErrorCode 0 on success, non-zero PETSc error code on failure.
 */
PetscErrorCode Validate_DrivenFlowConfiguration(UserCtx *user);


//================================================================================
//
//              HANDLER "CONSTRUCTOR" FUNCTION DECLARATIONS
//
// Each function is responsible for populating a BoundaryCondition struct
// with the correct function pointers for its specific behavior. They are
// implemented in BC_Handlers.c and called by the factory in Boundaries.c.
//
//================================================================================

/**
 * @brief Configures a BoundaryCondition object to behave as a no-slip, stationary wall.
 *
 * @param[in,out] bc Boundary object whose callbacks and handler metadata are installed.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_WallNoSlip(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object to behave as a free-slip wall.
 *
 * The wall is impenetrable and exerts no shear: the normal velocity vanishes and the
 * tangential velocity has zero normal gradient, which is also the condition at a plane
 * of symmetry. The boundary value follows the adjacent velocity, so the handler also
 * provides `UpdateUbcs`.
 *
 * @param[in,out] bc Boundary object whose callbacks and handler metadata are installed.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_WallFreeSlip(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object as an inlet whose velocity is a configured
 *        source: expressions over position, time and grid-line fractions, in the Cartesian,
 *        curvilinear or face-normal frame, a PICSLICE file, or a file with expressions added
 *        to it, optionally rescaled to a bulk velocity or flow rate, with optional synthetic
 *        fluctuations.
 *
 * The face's `source_id` parameter names the options `-face_source_<id>_*` that hold the
 * source (see PicurvVelocitySourceCreate()) and its optional `_bulk_velocity` or `_flow_rate`
 * target. A `source_file` parameter names a staged PICSLICE file of solver-unit values, one per
 * interior face slot: a normal speed, or a Cartesian velocity with three components, in one
 * frame or in several frames interpolated in time. Expressions in the file's frame, when
 * given, are added to it, and the target then rescales the expressions alone. The
 * `-face_source_<id>_fluct*` options add digital-filter fluctuations after the rescaling.
 *
 * @param bc A pointer to the generic BoundaryCondition object to be configured.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_InletPrescribedVelocity(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object for conservative outlet treatment.
 *
 * The constructed handler applies outlet updates that preserve the solver's
 * global mass/flux consistency assumptions.
 *
 * @param bc A pointer to the generic BoundaryCondition object to be configured.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_OutletConservation(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object for geometric periodic coupling.
 *
 * This constructor wires periodic boundary callbacks that exchange values across
 * opposite faces according to the configured periodic directions.
 *
 * @param bc A pointer to the generic BoundaryCondition object to be configured.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_PeriodicGeometric(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object for periodic driven-flow forcing.
 *
 * This constructor wires the periodic callbacks that enforce a prescribed driving
 * strategy (for example constant target flux) on a periodic direction pair.
 *
 * @param bc A pointer to the generic BoundaryCondition object to be configured.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_PeriodicDrivenConstant(BoundaryCondition *bc);

/**
 * @brief Configures a BoundaryCondition object for initial-flux periodic driving.
 *
 * Wires the same periodic callbacks as Create_PeriodicDrivenConstant(), but the
 * target flux is measured from the field the run starts with rather than read
 * from the bcs file, so this handler takes no `target_flux` parameter. The
 * latched target is checkpointed so a restart holds the original value.
 *
 * @param bc A pointer to the generic BoundaryCondition object to be configured.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_PeriodicDrivenInitial(BoundaryCondition *bc);

/**
 * @brief Creates a wall moving along itself at a velocity source, the prescribed inlet's without its flux.
 * @param bc Boundary condition to fill.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode Create_WallMoving(BoundaryCondition *bc);

/**
 * @brief Appends each prescribed-velocity inlet's flow rate and mean normal speed this step to
 *        `inlet_flow.csv`. Collective.
 * @param user Block.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode LogPrescribedFlowDiagnostics(UserCtx *user);

/** @brief What a conservation outlet's backflow clip decided and applied in the current step. */
typedef struct OutletBackflowRecord {
    PetscInt  reversed_faces; /**< Faces the uniform correction would leave with flux into the domain. */
    PetscReal reversed_area;  /**< Their area, in solver units. */
    PetscInt  clipped_faces;  /**< Faces the clip zeroed: copied flux into the domain; 0 unless clip_active. */
    PetscBool clip_active;    /**< The step's last Apply wrote the clip rule rather than the uniform rule. */
    PetscReal psi;            /**< The factor that Apply scaled the unclipped faces by; 1 when it did not clip. */
} OutletBackflowRecord;

/**
 * @brief Reads the backflow-clip record of one face for the current step (`simCtx->step`).
 * @details Every value is global over the face, reduced by the handler's own decision pass, so
 *          any rank may read it and the call communicates nothing. A face without a
 *          conservation outlet, or one whose handler has not decided this step, gives zeros
 *          and `psi = 1`.
 * @param[in]  user   Block.
 * @param[in]  face   Face to read.
 * @param[out] record The step's record.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode GetOutletBackflowRecord(const UserCtx *user, BCFace face, OutletBackflowRecord *record);

#endif // BC_HANDLERS_H

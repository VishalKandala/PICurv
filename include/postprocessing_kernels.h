#ifndef POSTPROCESSING_KERNELS_H
#define POSTPROCESSING_KERNELS_H

#include "variables.h"
#include "logging.h"
#include "io.h" // For the UpdateLocalGhosts function prototype
#include "statistics_accumulator.h"

// Function prototypes for post-processing kernels

/**
 * @brief Interpolates a cell-centered field to nodal locations using local stencil averaging.
 *
 * The kernel reads the input field by name, computes nodal values, and stores the
 * output in the named destination field. Both fields must already exist in the
 * current `UserCtx`.
 *
 * @param[in,out] user           Block-level context that owns the source and destination vectors.
 * @param[in]     in_field_name  Name of the input field to sample.
 * @param[in]     out_field_name Name of the output field to populate.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ComputeNodalAverage(UserCtx* user, const char* in_field_name, const char* out_field_name);

/**
 * @brief Computes the Q-criterion diagnostic from the local velocity-gradient tensor.
 *
 * This kernel evaluates rotational versus strain-rate dominance and writes the
 * result into the configured Q-criterion output vector for visualization and flow
 * feature identification.
 *
 * @param[in,out] user Block-level context containing velocity fields and target output storage.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ComputeQCriterion(UserCtx* user);

/**
 * @brief Normalizes pressure using the value at the configured logical grid point.
 *
 * The owning rank reads the reference value, shares it collectively, and every
 * rank subtracts it in-place from its distributed portion of the field.
 *
 * @param[in,out] user                Block-level context containing pressure and reference configuration.
 * @param[in]     relative_field_name Name of the field to normalize.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode NormalizeRelativeField(UserCtx* user, const char* relative_field_name);

// Add more post-processing kernel prototypes as needed
//  =========================================================================
//  Dimensionalization Kernels
//  =========================================================================
/**
 * @brief Scales a specified field from non-dimensional to dimensional units in-place.
 *
 * Resolves the name in the Eulerian field catalog, then the particle field catalog,
 * and scales the field's storage (its global Vec, the DM coordinates, or its DMSwarm
 * field) by the reference scale of the dimension recorded on its catalog entry.
 * A name in both catalogs (for example "Psi" or "Diffusivity") selects the Eulerian
 * field; scale a particle field by its id with \ref DimensionalizeParticleField().
 *
 * @param[in,out] user        The UserCtx whose storage is modified.
 * @param[in]     field_name  Case-insensitive catalogued name or alias, e.g. "Ucat",
 *                            "Nu_t", "Coordinates", "ParticlePosition".
 * @return Zero on success; `PETSC_ERR_ARG_UNKNOWN_TYPE` for a name in neither catalog,
 *         and `PETSC_ERR_ARG_WRONGSTATE` for a field without a fixed dimension or without
 *         storage in this run.
 */
PetscErrorCode DimensionalizeField(UserCtx *user, const char *field_name);

/**
 * @brief Scales a particle field in `user->swarm` from non-dimensional to dimensional units in-place.
 *
 * Takes the field by id, so a particle field whose name is also an Eulerian field name
 * is scaled in the swarm, by the reference scale of the dimension on its catalog entry.
 * A scale of one leaves the field untouched.
 *
 * @param[in,out] user        The UserCtx whose swarm field is modified.
 * @param[in]     particle_id Catalogued particle field id; the field must be registered on the swarm.
 * @return Zero on success; `PETSC_ERR_ARG_WRONGSTATE` for a field without a fixed dimension.
 */
PetscErrorCode DimensionalizeParticleField(UserCtx *user, ParticleFieldId particle_id);

// ===========================================================================
// Particle Post-Processing Kernels
// ===========================================================================


/**
 * @brief Computes the specific kinetic energy (KE per unit mass) for each particle.
 *
 * This kernel calculates SKE = 0.5 * |velocity|^2. It requires that the
 * velocity field exists and will populate the specific kinetic energy field.
 * The output field must be registered before this kernel is called.
 *
 * @param user           The UserCtx containing the DMSwarm.
 * @param velocity_field The name of the input vector field for particle velocity.
 * @param ske_field      The name of the output scalar field to store specific KE.
 * @return PetscErrorCode
 */
PetscErrorCode ComputeSpecificKE(UserCtx* user, const char* velocity_field, const char* ske_field);

/**
 * @brief Computes the displacement magnitude |r_i - r_0| for each particle (per-particle VTK kernel).
 *
 * Reference point r_0 = (simCtx->psrc_x, psrc_y, psrc_z).  Writes the scalar displacement to
 * post_swarm[disp_field].  This is a visualisation kernel only — use ComputeParticleMSD from
 * particle_statistics.h for quantitative global statistics.
 *
 * @param user       The UserCtx containing the DMSwarms.
 * @param disp_field Name of the output scalar field in post_swarm.
 * @return PetscErrorCode
 */
PetscErrorCode ComputeDisplacement(UserCtx *user, const char *disp_field);

/**
 * @brief Derives one accumulated statistic and converts it to nodal values.
 *
 * The counterpart of ComputeNodalAverage() for accumulated window state: it takes an
 * index into a window's requested output set, normalizes the centered state behind
 * it, and leaves the result in the shared post-processing staging field ready for
 * output. The staging vectors are reused between calls, so a caller must consume the
 * result before requesting the next one.
 *
 * With `global_operations.dimensionalize` set, the result carries physical units: the
 * source field's reference scale raised to the power the derived kind carries: a mean
 * and an RMS are linear in it, a Reynolds stress and a turbulent kinetic energy
 * quadratic. A co-moment flux relates two possibly different fields, so its factor is
 * the product of their scales rather than one squared. That is what the per-field
 * scaling table alone cannot express, and why one blanket velocity factor would have
 * been wrong for three of the five kinds.
 *
 * @param[in]  user         Block context holding the staging fields.
 * @param[in]  definition   Window or ensemble whose state is derived.
 * @param[in]  storage      Its accumulated state.
 * @param[in]  outputs      Comma-separated output kinds the recipe requested.
 * @param[in]  output_index Index into that output set.
 * @param[out] out_name     Name of the derived field, window qualified.
 * @param[in]  name_size    Capacity of @p out_name.
 * @param[out] out_vec      Nodal vector holding the result; borrowed, not owned.
 * @param[out] out_components Component count of the result.
 * @return Zero on success, or a PETSc error.
 */
PetscErrorCode ComputeWindowStatisticNodal(UserCtx *user, const PicurvWindowDefinition *definition,
                                           const PicurvWindowStorage *storage,
                                           const char *outputs, PetscInt output_index,
                                           char *out_name, size_t name_size,
                                           Vec *out_vec, PetscInt *out_components);

/**
 * @brief Writes a window's statistics merged over homogeneous directions as a profile.
 *
 * Merges the pointwise state over the selected directions through
 * `PicurvWindowStorageReduce()`, derives every requested output from the merged state,
 * and writes one CSV row per retained slot the window sampled: the slot's 0-based cell
 * index along each retained direction, its mean cell-centre coordinates, and each
 * derived output, a vector one column per component. A variance or stress is that of
 * the slot's whole sample set, including the spread of the point means across it.
 * `point_variance` is the exception: it is derived at each point first and averaged
 * over the points of the slot that sampled it, each counted once, so it excludes that
 * spread. Selecting every direction gives one row for the whole domain.
 *
 * With `global_operations.dimensionalize` set, the outputs and coordinates are physical.
 *
 * @param[in] user              Block context holding the staging fields.
 * @param[in] definition        Window or ensemble whose state is reduced.
 * @param[in] storage           Its pointwise state.
 * @param[in] outputs           Comma-separated output kinds the recipe requested.
 * @param[in] average_direction Directions to merge over, in `(i, j, k)` order.
 * @param[in] output_prefix     Output path prefix; `_profile_<name>_<step>.csv` is appended.
 * @param[in] ti                Step being processed.
 * @return Zero on success, or a PETSc error.
 */
PetscErrorCode ComputeWindowStatisticsProfile(UserCtx *user, const PicurvWindowDefinition *definition,
                                              const PicurvWindowStorage *storage, const char *outputs,
                                              const PetscBool average_direction[3],
                                              const char *output_prefix, PetscInt ti);

/**
 * @brief Appends one convergence row for an accumulated window to its CSV history.
 *
 * The counterpart of ComputeParticleMSD() for Eulerian window state: it reduces the
 * window to the few numbers that answer whether it has run long enough — sample
 * count, total weight, represented time, the per-point valid-fraction range, and the
 * mean turbulent kinetic energy — and appends them as one row per processed step.
 * No single field snapshot can answer that question, which is why the history exists
 * beside the field output rather than instead of it.
 *
 * The mean is taken over the fluid cells the window actually sampled. Cells outside
 * the target domain, and cells a moving mask excluded, hold zeros that mean "never
 * measured"; averaging over them would scale the result down by the fraction of the
 * grid the window never covered.
 *
 * @param[in] user          Block context holding the accumulators and staging fields.
 * @param[in] window_index  Window to summarize.
 * @param[in] output_prefix Output path prefix; the window name and `.csv` are appended.
 * @param[in] ti            Step being processed, recorded as the row's key.
 * @return Zero on success, or a PETSc error.
 */
PetscErrorCode ComputeWindowStatisticsSummary(UserCtx *user, PetscInt window_index,
                                              const char *output_prefix, PetscInt ti);

#endif // POSTPROCESSING_KERNELS_H

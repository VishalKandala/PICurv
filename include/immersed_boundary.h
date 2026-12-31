#ifndef IMMERSED_BOUNDARY_H
#define IMMERSED_BOUNDARY_H

/**
 * @file immersed_boundary.h
 * @brief Stationary immersed bodies: their surfaces, the signed distance to them, the type of
 *        every cell, and the donors of the cells next to a body.
 *
 * A body is a closed triangle surface the conductor stages in solver units. Setup computes the
 * signed distance once, sets `CellType` from it, and records what the velocity step needs at
 * each CELL_IMMERSED_BOUNDARY cell. Nothing here changes during a run.
 */

#include "variables.h"
#include "expression.h"

/** @brief One node of the search tree over a surface's triangles. */
typedef struct ImmersedSurfaceNode {
    Cmpnts   min_coords, max_coords; /**< Bounds of the node's triangles. */
    PetscInt first, count;           /**< A leaf's range of `ImmersedSurface::triangle_order`; `count` is 0 in an inner node. */
    PetscInt second_child;           /**< An inner node's second child; its first child is the next node. */
} ImmersedSurfaceNode;

/** @brief A closed triangle surface in solver units, wound so that its normals point out of the closed volume. */
typedef struct ImmersedSurface {
    PetscInt   num_vertices, num_triangles;
    Cmpnts    *vertices;
    PetscInt (*triangles)[3];        /**< Vertex numbers of each triangle, from 0. */
    Cmpnts    *triangle_normals;     /**< Unit normal of each triangle. */
    Cmpnts   (*edge_normals)[3];     /**< Sum of the two triangle normals meeting at each edge; edge e joins vertices e and e+1. */
    Cmpnts    *vertex_normals;       /**< Angle-weighted sum of the triangle normals meeting at each vertex. */
    PetscInt   num_nodes;
    ImmersedSurfaceNode *nodes;      /**< Search tree, root first. */
    PetscInt  *triangle_order;       /**< Triangle numbers in leaf order. */
} ImmersedSurface;

/** @brief One entry of the case's `immersed_bodies`, with the cell counts setup found. */
struct ImmersedBody {
    char                 *name;
    char                 *surface_file;    /**< Staged PICSURF file. */
    ImmersedBodyFluidSide fluid_side;
    PetscBool             has_surface_velocity; /**< Its surface moves along itself, by `surface_velocity`; otherwise it is at rest. */
    PicurvVelocitySource  surface_velocity;     /**< Cartesian velocity of the surface [m/s], over x, y, z and t. */
    ImmersedSurface       surface;
    PetscInt64            solid_cells;     /**< Cells whose centre is in this body, on the finest level. */
    PetscInt64            boundary_cells;  /**< CELL_IMMERSED_BOUNDARY cells nearest this body. */
    PetscInt64            pocket_cells;    /**< Those that touch no solid cell but sit in a pocket of the boundary. */
    PetscInt64            reduced_donor_cells; /**< Those left with fewer than three donors. */
    PetscReal             flux_area;       /**< Area of the faces between fluid cells and this body's boundary cells. */
    PetscReal             net_flux;        /**< Flux into the body through them before the last BalanceImmersedBodyFlux(). */
    /* Set by ComputeImmersedBodyForces(), per unit density. Torques are about the origin of the coordinates. */
    Cmpnts                pressure_force;  /**< Force of the fluid's pressure through the faces between fluid cells and this body's boundary cells. */
    Cmpnts                viscous_force;   /**< Force of the viscous stress through them. */
    Cmpnts                torque;          /**< Torque of both. */
    Cmpnts                momentum_inflow; /**< Momentum the flow carries into the body's boundary cells through them; in neither force. */
    PetscReal             wetted_area;     /**< Area of its surface inside the domain and outside the other bodies. */
    Cmpnts                surface_pressure_force; /**< Force of the pressure, summed over that surface instead. */
    Cmpnts                surface_friction_force; /**< Force of the friction on it. */
    Cmpnts                surface_torque;  /**< Torque of both. */
};

/** @brief What the velocity of one CELL_IMMERSED_BOUNDARY cell is set from. */
struct ImmersedBoundaryCell {
    PetscInt  i, j, k;
    PetscInt  body;              /**< Index of the nearest body. */
    Cmpnts    surface_point;     /**< Nearest point of that body's surface. */
    Cmpnts    normal;            /**< Unit normal at that point, into the fluid. */
    Cmpnts    surface_velocity;  /**< Velocity of the surface there, solver units. */
    Cmpnts    surface_shear;     /**< Gradient along the surface of the surface velocity's component along `normal`. */
    PetscReal wall_distance;     /**< From the surface point to the cell centre. */
    PetscReal donor_distance;    /**< From the surface to the donor point, along the normal; at least `wall_distance`. */
    PetscInt  num_donors;        /**< 0 to 3; 0 when every neighbour is solid, and the cell takes the wall's velocity. */
    PetscInt  donor_cells[3][3]; /**< i, j, k of each donor, all within one cell. */
    PetscReal donor_weights[3];  /**< Sum to 1 over the donors. */
};

/**
 * @brief One face of a CELL_IMMERSED_BOUNDARY cell, between cell (i, j, k) and the next along `axis`.
 * @details Its flux is the component `axis` of `Ucont` at (i, j, k).
 */
struct ImmersedBoundaryFace {
    PetscInt  i, j, k, axis;
    PetscInt  body;      /**< Body of the boundary cell beside it. */
    PetscInt  into_body; /**< +1 where a positive flux leaves the fluid for the boundary cell, -1 where it leaves
                              the boundary cell for the fluid, 0 where neither side is fluid. */
    PetscReal area;
};

/** @brief A piece of a body's wetted surface, no larger than the cells beside it. */
struct ImmersedSurfacePatch {
    PetscInt cell;        /**< Entry of `immersed_boundary_cells` whose surface point is nearest. */
    Cmpnts   centre;
    Cmpnts   area_vector; /**< Its area along its normal, into the fluid. */
};

/**
 * @brief Read the immersed-body options: how many bodies, and each one's name, staged surface and fluid side.
 * @details Reads `-immersed_body_count` and `-immersed_body_<n>_name`, `_surface_file`,
 *          `_fluid_side` and, for a surface that moves along itself, `_surface_velocity_frame` and
 *          `_surface_velocity_expr_<c>`. The surfaces themselves are read by SetupImmersedBodies(). Collective.
 * @param[in,out] simCtx Simulation context receiving the bodies.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ImmersedBodiesCreate(SimCtx *simCtx);

/**
 * @brief Release what ImmersedBodiesCreate() and SetupImmersedBodies() allocated in the context.
 * @param[in,out] simCtx Simulation context.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ImmersedBodiesDestroy(SimCtx *simCtx);

/**
 * @brief Compute a surface's normals and search tree from its vertices and triangles.
 * @details Stops if an edge is not shared by exactly two triangles that wind opposite ways
 *          along it, because the side of such a surface is undefined.
 * @param[in,out] surface Surface whose vertices and triangles are set.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ImmersedSurfaceBuildSearch(ImmersedSurface *surface);

/**
 * @brief Free a surface's arrays and clear it.
 * @param[in,out] surface Surface to free.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ImmersedSurfaceDestroy(ImmersedSurface *surface);

/**
 * @brief The surface point nearest a location, and the signed distance to it.
 * @details The sign comes from the pseudonormal of the triangle, edge or vertex holding the
 *          nearest point, which is right for every closed surface. Among equally near triangles
 *          the lowest-numbered one is used, so the result does not depend on the search order.
 * @param[in]  surface  Surface prepared by ImmersedSurfaceBuildSearch().
 * @param[in]  location Query location, solver units.
 * @param[out] nearest  Nearest point of the surface.
 * @param[out] distance Distance, positive outside the closed surface and negative inside.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ImmersedSurfaceFindNearestPoint(const ImmersedSurface *surface, Cmpnts location,
                                               Cmpnts *nearest, PetscReal *distance);

/**
 * @brief Fill `SurfaceDistance` at every interior cell centre: positive in the fluid, negative in a body.
 * @details Over several bodies it is the smallest signed distance, so a cell is fluid only if
 *          every body has it on its fluid side. A centre within round-off of a surface gets 0.
 *          Dummy cells of a non-periodic axis stay 0.
 *          Adds this rank's cells to each body's `solid_cells`. Collective.
 * @param[in,out] user Block on the finest level.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ComputeSurfaceDistance(UserCtx *user);

/**
 * @brief Set `CellType` from `SurfaceDistance` on the finest level.
 * @details CELL_SOLID where the distance is not positive; CELL_IMMERSED_BOUNDARY where any of
 *          the 26 neighbours is solid, and, repeated until nothing changes, where more than
 *          three of the six face neighbours are not fluid; CELL_FLUID elsewhere, including the
 *          dummy cells of a non-periodic axis. Collective.
 * @param[in,out] user Block on the finest level.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ClassifyImmersedCells(UserCtx *user);

/**
 * @brief Stop unless the fluid cells form one region connected through cell faces.
 * @details The pressure solve removes one constant over all fluid cells, so a region cut off
 *          from the rest would leave it singular. Collective.
 * @param[in] user Block on the finest level, classified.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode CheckFluidIsConnected(UserCtx *user);

/**
 * @brief Set a coarser level's `CellType` from the next finer one.
 * @details A coarse cell is CELL_SOLID where none of the fine cells it covers is fluid, or
 *          where its six face neighbours are all blocked; otherwise CELL_FLUID. Collective.
 * @param[in]     fine   Finer level of the block.
 * @param[in,out] coarse Coarser level of the block.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode RestrictCellTypes(UserCtx *fine, UserCtx *coarse);

/**
 * @brief Record the wall point and donors of every CELL_IMMERSED_BOUNDARY cell this rank owns.
 * @details The donors are the three neighbouring cell centres around the point where the normal
 *          through the cell leaves the box of its 26 neighbours. A solid donor is dropped and
 *          the other weights rescaled. Where the normal meets no neighbours, as beside a domain
 *          face, one neighbour is used. Adds this rank's cells to each body's counts.
 * @param[in,out] user Block on the finest level, classified.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode BuildImmersedBoundaryCells(UserCtx *user);

/**
 * @brief List the faces of the CELL_IMMERSED_BOUNDARY cells this rank owns, and the fluid cells beside them.
 * @details A face on the domain boundary belongs to its boundary handler and is left out; the seam
 *          of a periodic axis is listed once, at the index its duplicate is copied from.
 *          Adds the area this rank owns to each body's `flux_area`. Collective.
 * @param[in,out] user Block on the finest level, after BuildImmersedBoundaryCells().
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode BuildImmersedBoundaryFaces(UserCtx *user);

/**
 * @brief Cut the bodies' wetted surfaces into pieces and give each to the nearest boundary cell of its body.
 * @details A triangle is halved across its longest edge until it is no longer than the thinnest side
 *          of that cell. What lies beyond a domain face, or inside another body, is left out, so a
 *          surface that extends past a periodic seam or a domain face counts only its part in the
 *          domain. Adds the area to each body's `wetted_area`. Collective.
 * @param[in,out] user Block on the finest level, after BuildImmersedBoundaryCells().
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode BuildImmersedSurfacePatches(UserCtx *user);

/**
 * @brief Zero a velocity on every face of a cell that is not fluid, and in every such cell.
 * @details Gives a velocity set without the body, by an initial condition or a checkpoint from
 *          a run without it, no flow through the body.
 * @param[in]     user  Block on the finest level, classified.
 * @param[in,out] ucont Global contravariant velocity, `Ucont` or one of its time levels.
 * @param[in,out] ucat  Global Cartesian velocity, or NULL.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ZeroImmersedBodyVelocity(UserCtx *user, Vec ucont, Vec ucat);

/**
 * @brief Set the velocity of the CELL_IMMERSED_BOUNDARY cells from the wall and their donors.
 * @details The velocity varies linearly along the wall normal, from the surface's at the surface point to
 *          the donors' weighted mean at `donor_distance`; the cell takes its value at `wall_distance`.
 *          Beside a surface at rest the part along the normal varies with distance squared instead.
 *
 *          With @p set_fluxes, each face of those cells then takes the mean velocity of its two
 *          cells, and the fluid cells beside them are recomputed from their faces. As the donors
 *          are among those cells, and among the boundary cells themselves, the sequence is
 *          repeated IMMERSED_VELOCITY_SWEEPS times. The first sweep starts from the boundary
 *          cells' own face fluxes, so the result is a function of `Ucont` alone, as the
 *          Newton-Krylov residual requires.
 *
 *          Without it, the face fluxes stay as they are and the pressure of the cells is set to
 *          their donors' mean: after a projection the fluxes conserve mass and must not change.
 *
 *          On entry `lUcont` and the fluid cells of `Ucat` are current. On exit `Ucont` and
 *          `lUcont` are, and `Ucat` needs its ghosts refreshed. Collective.
 * @param[in,out] user       Block on the finest level.
 * @param[in]     set_fluxes Whether to set the fluxes through the cells' faces.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ReconstructImmersedVelocity(UserCtx *user, PetscBool set_fluxes);

/**
 * @brief Remove the net flux through each body, spread over its faces by area.
 * @details A closed surface at rest passes no fluid, but interpolated velocities do not sum to
 *          zero over its stepped faces, and the pressure equation has no solution unless they do.
 *          Records each body's `net_flux` before the correction. Writes the global `Ucont`; the
 *          caller refreshes its ghosts and periodic duplicates. Collective.
 * @param[in,out] user Block on the finest level.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode BalanceImmersedBodyFlux(UserCtx *user);

/**
 * @brief Compute the force and torque of the fluid on each body, over the grid's faces and over the surface.
 * @details The first sum runs over the faces between fluid cells and the body's boundary cells: each
 *          takes the pressure of its fluid cell and the viscous stress of its boundary cell, whose
 *          velocity gradient leaves out solid cells. The momentum carried through the same faces is
 *          kept apart as `momentum_inflow`. The second sum runs over the wetted surface: every piece
 *          takes the pressure of its boundary cell, and the friction of the straight line that sets
 *          that cell's velocity: the change of the velocity along the surface over the wall distance,
 *          plus `surface_shear` where the surface moves. The viscosity is the molecular one in both.
 *          Results are in solver units. Collective.
 * @param[in] user Block on the finest level, with `Ucat`, `Ucont`, `P` and their local copies current.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode ComputeImmersedBodyForces(UserCtx *user);

/**
 * @brief Append one row per body to `<analysis_dir>/immersed_bodies.csv`: the net flux the last
 *        balance removed and the force and torque of the fluid, in physical units. Does nothing
 *        without bodies. Collective.
 * @param[in] user Block on the finest level.
 * @return PetscErrorCode 0 on success.
 */
PetscErrorCode LogImmersedBodyDiagnostics(UserCtx *user);

#endif /* IMMERSED_BOUNDARY_H */

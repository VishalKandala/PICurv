#include "immersed_boundary.h"
#include "Boundaries.h"
#include "io.h"
#include "logging.h"
#include "setup.h"

/** @brief Triangles a leaf of the search tree holds at most. */
#define IMMERSED_SURFACE_LEAF_TRIANGLES 4
/** @brief A location this close to a surface, as a fraction of the surface's size, is on it. */
#define IMMERSED_SURFACE_CONTACT 1.0e-10
/** @brief Times ReconstructImmersedVelocity() repeats its dependent values. */
#define IMMERSED_VELOCITY_SWEEPS 6
/** @brief Pending nodes a tree walk can hold; the tree halves its triangles, so its depth stays far below this. */
#define IMMERSED_SURFACE_MAX_DEPTH 64

/* ------------------------------------------------------------------------- */
/*                               Vector algebra                              */
/* ------------------------------------------------------------------------- */

/** @brief The vector from point b to point a. */
static inline Cmpnts Difference(Cmpnts a, Cmpnts b)
{
    const Cmpnts d = {a.x - b.x, a.y - b.y, a.z - b.z};
    return d;
}

/** @brief Point a moved by s times vector b. */
static inline Cmpnts AddScaled(Cmpnts a, PetscReal s, Cmpnts b)
{
    const Cmpnts c = {a.x + s * b.x, a.y + s * b.y, a.z + s * b.z};
    return c;
}

/** @brief The scalar product of two vectors. */
static inline PetscReal DotProduct(Cmpnts a, Cmpnts b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

/** @brief The vector product of two vectors. */
static inline Cmpnts CrossProduct(Cmpnts a, Cmpnts b)
{
    const Cmpnts c = {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
    return c;
}

/** @brief One component of a vector: 0 is x, 1 is y, 2 is z. */
static inline PetscReal Component(Cmpnts a, PetscInt axis)
{
    return axis == 0 ? a.x : (axis == 1 ? a.y : a.z);
}

/* ------------------------------------------------------------------------- */
/*                             Bodies and options                            */
/* ------------------------------------------------------------------------- */

/**
 * @brief Implementation of \ref ImmersedBodiesCreate().
 * @see ImmersedBodiesCreate()
 */
PetscErrorCode ImmersedBodiesCreate(SimCtx *simCtx)
{
    PetscInt  count = 0;
    PetscBool found = PETSC_FALSE;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(PetscOptionsGetInt(NULL, NULL, "-immersed_body_count", &count, &found));
    if (!found || count == 0) { PROFILE_FUNCTION_END; PetscFunctionReturn(0); }
    PetscCheck(count > 0, PETSC_COMM_WORLD, PETSC_ERR_ARG_OUTOFRANGE,
               "-immersed_body_count must not be negative (got %" PetscInt_FMT ").", count);
    PetscCall(PetscCalloc1(count, &simCtx->immersedBodies));
    simCtx->immersedBodyCount = count;
    for (PetscInt n = 0; n < count; ++n) {
        struct ImmersedBody *body = &simCtx->immersedBodies[n];
        char                 option[128], text[PETSC_MAX_PATH_LEN];

        PetscCall(PetscSNPrintf(option, sizeof(option), "-immersed_body_%" PetscInt_FMT "_name", n));
        PetscCall(PetscOptionsGetString(NULL, NULL, option, text, sizeof(text), &found));
        PetscCheck(found, PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "%s is missing.", option);
        PetscCall(PetscStrallocpy(text, &body->name));
        PetscCall(PetscSNPrintf(option, sizeof(option), "-immersed_body_%" PetscInt_FMT "_surface_file", n));
        PetscCall(PetscOptionsGetString(NULL, NULL, option, text, sizeof(text), &found));
        PetscCheck(found, PETSC_COMM_WORLD, PETSC_ERR_ARG_WRONG, "%s is missing.", option);
        PetscCall(PetscStrallocpy(text, &body->surface_file));
        PetscCall(PetscSNPrintf(option, sizeof(option), "-immersed_body_%" PetscInt_FMT "_fluid_side", n));
        PetscCall(PetscOptionsGetString(NULL, NULL, option, text, sizeof(text), &found));
        PetscCheck(found && (!strcmp(text, "outside") || !strcmp(text, "inside")), PETSC_COMM_WORLD,
                   PETSC_ERR_ARG_WRONG, "%s must be 'outside' or 'inside'.", option);
        body->fluid_side = strcmp(text, "inside") ? FLUID_OUTSIDE : FLUID_INSIDE;
        PetscCall(PetscSNPrintf(option, sizeof(option), "-immersed_body_%" PetscInt_FMT "_surface_velocity_frame", n));
        PetscCall(PetscOptionsHasName(NULL, NULL, option, &body->has_surface_velocity));
        if (body->has_surface_velocity) {
            PetscCall(PetscSNPrintf(option, sizeof(option), "immersed_body_%" PetscInt_FMT "_surface_velocity", n));
            PetscCall(PicurvVelocitySourceCreate(option, PETSC_FALSE, PETSC_FALSE, PETSC_FALSE, &body->surface_velocity));
            PetscCheck(body->surface_velocity.frame == PICURV_SOURCE_FRAME_CARTESIAN && !body->surface_velocity.bulk, PETSC_COMM_WORLD,
                       PETSC_ERR_USER_INPUT, "Immersed body '%s': the surface velocity must be cartesian, without a bulk velocity.", body->name);
            for (PetscInt component = 0; component < 3; ++component) {
                for (PetscInt variable = PICURV_SOURCE_VAR_XI; variable <= PICURV_SOURCE_VAR_L_ZETA; ++variable) {
                    PetscBool used = PETSC_FALSE;
                    PetscCall(PicurvExpressionUsesVariable(body->surface_velocity.component[component], variable, &used));
                    PetscCheck(!used, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT, "Immersed body '%s': its surface lies on no grid line, "
                               "so the surface velocity reads x, y, z and t only.", body->name);
                }
            }
        }
        LOG_ALLOW(GLOBAL, LOG_DEBUG, "Immersed body %" PetscInt_FMT " '%s': fluid %s, surface %s.\n", n, body->name,
                  ImmersedBodyFluidSideToString(body->fluid_side), body->surface_file);
    }
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref ImmersedBodiesDestroy().
 * @see ImmersedBodiesDestroy()
 */
PetscErrorCode ImmersedBodiesDestroy(SimCtx *simCtx)
{
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        struct ImmersedBody *body = &simCtx->immersedBodies[n];
        PetscCall(PetscFree(body->name));
        PetscCall(PetscFree(body->surface_file));
        PetscCall(PicurvVelocitySourceDestroy(&body->surface_velocity));
        PetscCall(ImmersedSurfaceDestroy(&body->surface));
    }
    PetscCall(PetscFree(simCtx->immersedBodies));
    simCtx->immersedBodyCount = 0;
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref ImmersedSurfaceDestroy().
 * @see ImmersedSurfaceDestroy()
 */
PetscErrorCode ImmersedSurfaceDestroy(ImmersedSurface *surface)
{
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(PetscFree(surface->vertices));
    PetscCall(PetscFree(surface->triangles));
    PetscCall(PetscFree(surface->triangle_normals));
    PetscCall(PetscFree(surface->edge_normals));
    PetscCall(PetscFree(surface->vertex_normals));
    PetscCall(PetscFree(surface->nodes));
    PetscCall(PetscFree(surface->triangle_order));
    PetscCall(PetscMemzero(surface, sizeof(*surface)));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/* ------------------------------------------------------------------------- */
/*                     Nearest point of a triangle surface                   */
/* ------------------------------------------------------------------------- */

/**
 * @brief Set the triangle, edge and vertex normals of a surface.
 * @details Edges are matched through a list, per lower-numbered vertex, of the edges leaving it.
 */
static PetscErrorCode ComputeSurfaceNormals(ImmersedSurface *surface)
{
    const PetscInt num_vertices = surface->num_vertices, num_triangles = surface->num_triangles;
    PetscInt      *start = NULL, *fill = NULL, *edges = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(PetscMalloc1(num_triangles, &surface->triangle_normals));
    PetscCall(PetscMalloc1(num_triangles, &surface->edge_normals));
    PetscCall(PetscCalloc1(num_vertices, &surface->vertex_normals));
    PetscCall(PetscCalloc1(num_vertices + 1, &start));
    for (PetscInt triangle = 0; triangle < num_triangles; ++triangle) {
        const PetscInt *corner_vertices = surface->triangles[triangle];
        const Cmpnts    corner[3] = {surface->vertices[corner_vertices[0]], surface->vertices[corner_vertices[1]],
                                     surface->vertices[corner_vertices[2]]};
        const Cmpnts    area = CrossProduct(Difference(corner[1], corner[0]), Difference(corner[2], corner[0]));
        const PetscReal size = PetscSqrtReal(DotProduct(area, area));
        const Cmpnts    zero = {0.0, 0.0, 0.0};

        PetscCheck(size > 0.0, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE,
                   "Triangle %" PetscInt_FMT " of the surface has no area.", triangle);
        surface->triangle_normals[triangle] = AddScaled(zero, 1.0 / size, area);
        for (PetscInt n = 0; n < 3; ++n) {
            const Cmpnts    to_next = Difference(corner[(n + 1) % 3], corner[n]);
            const Cmpnts    to_previous = Difference(corner[(n + 2) % 3], corner[n]);
            const Cmpnts    side_product = CrossProduct(to_next, to_previous);
            const PetscReal angle = PetscAtan2Real(PetscSqrtReal(DotProduct(side_product, side_product)), DotProduct(to_next, to_previous));
            Cmpnts         *vertex_normal = &surface->vertex_normals[corner_vertices[n]];
            *vertex_normal = AddScaled(*vertex_normal, angle, surface->triangle_normals[triangle]);
            start[PetscMin(corner_vertices[n], corner_vertices[(n + 1) % 3]) + 1]++;
        }
    }
    for (PetscInt entry = 0; entry < num_vertices; ++entry) start[entry + 1] += start[entry];
    PetscCall(PetscMalloc2(num_vertices, &fill, 3 * num_triangles, &edges));
    PetscCall(PetscArraycpy(fill, start, num_vertices));
    for (PetscInt edge = 0; edge < 3 * num_triangles; ++edge) {
        const PetscInt *corner_vertices = surface->triangles[edge / 3];
        edges[fill[PetscMin(corner_vertices[edge % 3], corner_vertices[(edge % 3 + 1) % 3])]++] = edge;
    }
    for (PetscInt edge = 0; edge < 3 * num_triangles; ++edge) {
        const PetscInt *corner_vertices = surface->triangles[edge / 3];
        const PetscInt  from = corner_vertices[edge % 3], to = corner_vertices[(edge % 3 + 1) % 3], low = PetscMin(from, to);
        PetscInt        shared = 0, partner = -1;

        for (PetscInt entry = start[low]; entry < start[low + 1]; ++entry) {
            const PetscInt  other = edges[entry];
            const PetscInt *other_vertices = surface->triangles[other / 3];
            const PetscInt  other_from = other_vertices[other % 3], other_to = other_vertices[(other % 3 + 1) % 3];
            if (other == edge) continue;
            if (other_from == to && other_to == from) { shared++; partner = other / 3; }
            else if (other_from == from && other_to == to) shared += 2;
        }
        PetscCheck(shared == 1, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG,
                   "The surface is not closed and consistently wound: the edge of triangle %" PetscInt_FMT
                   " between vertices %" PetscInt_FMT " and %" PetscInt_FMT " has no single opposite edge.",
                   edge / 3, from, to);
        surface->edge_normals[edge / 3][edge % 3] = AddScaled(surface->triangle_normals[edge / 3], 1.0, surface->triangle_normals[partner]);
    }
    PetscCall(PetscFree2(fill, edges));
    PetscCall(PetscFree(start));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Build the search-tree node over a range of `triangle_order`, then its children.
 * @details The range is split at the median triangle centre along the longest side of its bounds.
 */
static PetscErrorCode BuildSurfaceNode(ImmersedSurface *surface, PetscInt first, PetscInt count, PetscReal *keys)
{
    ImmersedSurfaceNode *node = &surface->nodes[surface->num_nodes++];
    PetscInt             axis = 0;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    node->min_coords = node->max_coords = surface->vertices[surface->triangles[surface->triangle_order[first]][0]];
    for (PetscInt n = first; n < first + count; ++n) {
        for (PetscInt c = 0; c < 3; ++c) {
            const Cmpnts p = surface->vertices[surface->triangles[surface->triangle_order[n]][c]];
            node->min_coords.x = PetscMin(node->min_coords.x, p.x); node->max_coords.x = PetscMax(node->max_coords.x, p.x);
            node->min_coords.y = PetscMin(node->min_coords.y, p.y); node->max_coords.y = PetscMax(node->max_coords.y, p.y);
            node->min_coords.z = PetscMin(node->min_coords.z, p.z); node->max_coords.z = PetscMax(node->max_coords.z, p.z);
        }
    }
    node->first = first;
    if (count <= IMMERSED_SURFACE_LEAF_TRIANGLES) {
        node->count = count;
        PROFILE_HELPER_END;
        PetscFunctionReturn(0);
    }
    {
        const Cmpnts size = Difference(node->max_coords, node->min_coords);
        if (size.y > Component(size, axis)) axis = 1;
        if (size.z > Component(size, axis)) axis = 2;
    }
    for (PetscInt n = first; n < first + count; ++n) {
        const PetscInt *v = surface->triangles[surface->triangle_order[n]];
        keys[n] = Component(surface->vertices[v[0]], axis) + Component(surface->vertices[v[1]], axis) +
                  Component(surface->vertices[v[2]], axis);
    }
    PetscCall(PetscSortRealWithArrayInt(count, &keys[first], &surface->triangle_order[first]));
    node->count = 0;
    PetscCall(BuildSurfaceNode(surface, first, count / 2, keys));
    node->second_child = surface->num_nodes;
    PetscCall(BuildSurfaceNode(surface, first + count / 2, count - count / 2, keys));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref ImmersedSurfaceBuildSearch().
 * @see ImmersedSurfaceBuildSearch()
 */
PetscErrorCode ImmersedSurfaceBuildSearch(ImmersedSurface *surface)
{
    PetscReal *keys = NULL;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCheck(surface->num_triangles > 0, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE, "The surface has no triangles.");
    PetscCall(ComputeSurfaceNormals(surface));
    PetscCall(PetscMalloc1(surface->num_triangles, &surface->triangle_order));
    PetscCall(PetscMalloc1(2 * surface->num_triangles, &surface->nodes));
    PetscCall(PetscMalloc1(surface->num_triangles, &keys));
    for (PetscInt t = 0; t < surface->num_triangles; ++t) surface->triangle_order[t] = t;
    surface->num_nodes = 0;
    PetscCall(BuildSurfaceNode(surface, 0, surface->num_triangles, keys));
    PetscCall(PetscFree(keys));
    LOG_ALLOW(GLOBAL, LOG_DEBUG, "Search tree: %" PetscInt_FMT " vertices, %" PetscInt_FMT " triangles, %" PetscInt_FMT
              " nodes; bounds (%.6e, %.6e, %.6e) to (%.6e, %.6e, %.6e).\n", surface->num_vertices, surface->num_triangles,
              surface->num_nodes, (double)surface->nodes[0].min_coords.x, (double)surface->nodes[0].min_coords.y,
              (double)surface->nodes[0].min_coords.z, (double)surface->nodes[0].max_coords.x,
              (double)surface->nodes[0].max_coords.y, (double)surface->nodes[0].max_coords.z);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/** @brief Squared distance from a location to a tree node's bounds; 0 inside them. */
static inline PetscReal NodeDistanceSquared(const ImmersedSurfaceNode *node, Cmpnts location)
{
    const PetscReal outside_x = PetscMax(PetscMax(node->min_coords.x - location.x, location.x - node->max_coords.x), 0.0);
    const PetscReal outside_y = PetscMax(PetscMax(node->min_coords.y - location.y, location.y - node->max_coords.y), 0.0);
    const PetscReal outside_z = PetscMax(PetscMax(node->min_coords.z - location.z, location.z - node->max_coords.z), 0.0);
    return outside_x * outside_x + outside_y * outside_y + outside_z * outside_z;
}

/**
 * @brief The point of one triangle nearest a location, and the pseudonormal of the vertex, edge
 *        or interior that holds it.
 * @details Finds the region of the triangle's plane the location projects into (Ericson,
 *          Real-Time Collision Detection, section 5.1.5).
 */
static inline Cmpnts NearestPointOfTriangle(const ImmersedSurface *surface, PetscInt triangle, Cmpnts location, Cmpnts *pseudonormal)
{
    const PetscInt *corner_vertices = surface->triangles[triangle];
    const Cmpnts    a = surface->vertices[corner_vertices[0]], b = surface->vertices[corner_vertices[1]];
    const Cmpnts    c = surface->vertices[corner_vertices[2]];
    const Cmpnts    ab = Difference(b, a), ac = Difference(c, a);
    const Cmpnts    ap = Difference(location, a), bp = Difference(location, b), cp = Difference(location, c);
    const PetscReal ab_dot_ap = DotProduct(ab, ap), ac_dot_ap = DotProduct(ac, ap);
    const PetscReal ab_dot_bp = DotProduct(ab, bp), ac_dot_bp = DotProduct(ac, bp);
    const PetscReal ab_dot_cp = DotProduct(ab, cp), ac_dot_cp = DotProduct(ac, cp);
    /* Barycentric weights of the projected location, times the triangle's squared double area. */
    const PetscReal area_a = ab_dot_bp * ac_dot_cp - ab_dot_cp * ac_dot_bp;
    const PetscReal area_b = ab_dot_cp * ac_dot_ap - ab_dot_ap * ac_dot_cp;
    const PetscReal area_c = ab_dot_ap * ac_dot_bp - ab_dot_bp * ac_dot_ap;

    if (ab_dot_ap <= 0.0 && ac_dot_ap <= 0.0) { *pseudonormal = surface->vertex_normals[corner_vertices[0]]; return a; }
    if (ab_dot_bp >= 0.0 && ac_dot_bp <= ab_dot_bp)  { *pseudonormal = surface->vertex_normals[corner_vertices[1]]; return b; }
    if (area_c <= 0.0 && ab_dot_ap >= 0.0 && ab_dot_bp <= 0.0) { *pseudonormal = surface->edge_normals[triangle][0]; return AddScaled(a, ab_dot_ap / (ab_dot_ap - ab_dot_bp), ab); }
    if (ac_dot_cp >= 0.0 && ab_dot_cp <= ac_dot_cp)  { *pseudonormal = surface->vertex_normals[corner_vertices[2]]; return c; }
    if (area_b <= 0.0 && ac_dot_ap >= 0.0 && ac_dot_cp <= 0.0) { *pseudonormal = surface->edge_normals[triangle][2]; return AddScaled(a, ac_dot_ap / (ac_dot_ap - ac_dot_cp), ac); }
    if (area_a <= 0.0 && ac_dot_bp - ab_dot_bp >= 0.0 && ab_dot_cp - ac_dot_cp >= 0.0) {
        *pseudonormal = surface->edge_normals[triangle][1];
        return AddScaled(b, (ac_dot_bp - ab_dot_bp) / ((ac_dot_bp - ab_dot_bp) + (ab_dot_cp - ac_dot_cp)), Difference(c, b));
    }
    *pseudonormal = surface->triangle_normals[triangle];
    return AddScaled(AddScaled(a, area_b / (area_a + area_b + area_c), ab), area_c / (area_a + area_b + area_c), ac);
}

/**
 * @brief Implementation of \ref ImmersedSurfaceFindNearestPoint().
 * @see ImmersedSurfaceFindNearestPoint()
 */
PetscErrorCode ImmersedSurfaceFindNearestPoint(const ImmersedSurface *surface, Cmpnts location,
                                               Cmpnts *nearest, PetscReal *distance)
{
    PetscInt  pending[IMMERSED_SURFACE_MAX_DEPTH], num_pending = 1, best_triangle = -1;
    PetscReal best_squared = PETSC_MAX_REAL;
    Cmpnts    best_normal = {0.0, 0.0, 0.0};

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    pending[0] = 0;
    while (num_pending > 0) {
        const PetscInt             node_number = pending[--num_pending];
        const ImmersedSurfaceNode *node = &surface->nodes[node_number];

        if (NodeDistanceSquared(node, location) > best_squared) continue;
        if (node->count == 0) {
            const PetscInt child[2] = {node_number + 1, node->second_child};
            const int      nearer = NodeDistanceSquared(&surface->nodes[child[1]], location) <
                                    NodeDistanceSquared(&surface->nodes[child[0]], location);
            PetscCheck(num_pending + 2 <= IMMERSED_SURFACE_MAX_DEPTH, PETSC_COMM_SELF, PETSC_ERR_PLIB,
                       "The surface search tree is deeper than its stack.");
            pending[num_pending++] = child[1 - nearer];
            pending[num_pending++] = child[nearer];
            continue;
        }
        for (PetscInt entry = node->first; entry < node->first + node->count; ++entry) {
            const PetscInt  triangle = surface->triangle_order[entry];
            Cmpnts          normal;
            const Cmpnts    point = NearestPointOfTriangle(surface, triangle, location, &normal);
            const Cmpnts    away = Difference(location, point);
            const PetscReal squared = DotProduct(away, away);

            if (squared < best_squared || (squared == best_squared && triangle < best_triangle)) {
                best_triangle = triangle;
                best_squared = squared;
                best_normal = normal;
                *nearest = point;
            }
        }
    }
    *distance = PetscSqrtReal(best_squared);
    if (DotProduct(Difference(location, *nearest), best_normal) < 0.0) *distance = -*distance;
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief The nearest body to a location, its surface point, and the distance, positive in the fluid.
 * @details A location within round-off of a surface gets distance 0, because the computed side
 *          and direction mean nothing there. A flat wall through a row of cell centres then has
 *          them all on the same side.
 */
static PetscErrorCode FindNearestBody(const SimCtx *simCtx, Cmpnts location, PetscInt excluded_body, PetscInt *body,
                                      Cmpnts *surface_point, PetscReal *distance)
{
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    *distance = PETSC_MAX_REAL;
    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        Cmpnts    point;
        PetscReal outward;

        if (n == excluded_body) continue;
        PetscCall(ImmersedSurfaceFindNearestPoint(&simCtx->immersedBodies[n].surface, location, &point, &outward));
        {
            const ImmersedSurfaceNode *root = &simCtx->immersedBodies[n].surface.nodes[0];
            const Cmpnts               size = Difference(root->max_coords, root->min_coords);
            if (PetscAbsReal(outward) <= IMMERSED_SURFACE_CONTACT * PetscMax(size.x, PetscMax(size.y, size.z))) outward = 0.0;
        }
        if (simCtx->immersedBodies[n].fluid_side == FLUID_INSIDE) outward = -outward;
        if (outward < *distance) { *distance = outward; *surface_point = point; *body = n; }
    }
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/* ------------------------------------------------------------------------- */
/*                         Distance, types and levels                        */
/* ------------------------------------------------------------------------- */

/**
 * @brief Implementation of \ref ComputeSurfaceDistance().
 * @see ComputeSurfaceDistance()
 */
PetscErrorCode ComputeSurfaceDistance(UserCtx *user)
{
    SimCtx         *simCtx = user->simCtx;
    const FieldId   fields[] = {FIELD_ID_SURFACE_DISTANCE};
    const Cmpnts ***cent = NULL;
    PetscReal    ***distance = NULL;
    PetscInt        lo[3], hi[3];

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetOwnedInteriorCellBounds(&user->info, lo, hi);
    PetscCall(VecSet(user->SurfaceDistance, 0.0));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Cent, (void *)&cent));
    PetscCall(DMDAVecGetArray(user->da, user->SurfaceDistance, &distance));
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                PetscInt body = 0;
                Cmpnts   point;
                PetscCall(FindNearestBody(simCtx, cent[k][j][i], -1, &body, &point, &distance[k][j][i]));
                if (distance[k][j][i] <= 0.0) simCtx->immersedBodies[body].solid_cells++;
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(user->da, user->SurfaceDistance, &distance));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Cent, (void *)&cent));
    PetscCall(SynchronizePeriodicCellFields(user, 1, fields));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_SURFACE_DISTANCE));
    LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: surface distance set at %" PetscInt_FMT " x %" PetscInt_FMT " x %" PetscInt_FMT
              " cells of block %" PetscInt_FMT ".\n", simCtx->rank, hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2], user->_this);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/** @brief Refresh `lCellType`, with the duplicate planes of periodic axes, after its cells were set. */
static PetscErrorCode PublishCellTypes(UserCtx *user)
{
    const FieldId fields[] = {FIELD_ID_CELL_TYPE};

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(SynchronizePeriodicCellFields(user, 1, fields));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_CELL_TYPE));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief How many of a cell's six face neighbours are not fluid. */
static inline PetscInt CountBlockedFaceNeighbours(const PetscReal ***cell_type, PetscInt i, PetscInt j, PetscInt k)
{
    return !CellIsFluid(cell_type[k][j][i - 1]) + !CellIsFluid(cell_type[k][j][i + 1]) +
           !CellIsFluid(cell_type[k][j - 1][i]) + !CellIsFluid(cell_type[k][j + 1][i]) +
           !CellIsFluid(cell_type[k - 1][j][i]) + !CellIsFluid(cell_type[k + 1][j][i]);
}

/** @brief Whether any of a cell's 26 neighbours is solid. */
static inline PetscBool CellTouchesSolid(const PetscReal ***cell_type, PetscInt i, PetscInt j, PetscInt k)
{
    for (PetscInt kk = k - 1; kk <= k + 1; ++kk)
        for (PetscInt jj = j - 1; jj <= j + 1; ++jj)
            for (PetscInt ii = i - 1; ii <= i + 1; ++ii)
                if (CellIsSolid(cell_type[kk][jj][ii])) return PETSC_TRUE;
    return PETSC_FALSE;
}

/**
 * @brief Implementation of \ref ClassifyImmersedCells().
 * @see ClassifyImmersedCells()
 */
PetscErrorCode ClassifyImmersedCells(UserCtx *user)
{
    const PetscReal ***distance = NULL, ***old_type = NULL;
    PetscReal       ***cell_type = NULL;
    PetscInt           lo[3], hi[3], changed = 1, marked;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetOwnedInteriorCellBounds(&user->info, lo, hi);
    PetscCall(VecSet(user->CellType, CELL_FLUID));
    PetscCall(DMDAVecGetArrayRead(user->da, user->SurfaceDistance, (void *)&distance));
    PetscCall(DMDAVecGetArray(user->da, user->CellType, &cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i)
                if (distance[k][j][i] <= 0.0) cell_type[k][j][i] = CELL_SOLID;
    PetscCall(DMDAVecRestoreArray(user->da, user->CellType, &cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->SurfaceDistance, (void *)&distance));
    PetscCall(PublishCellTypes(user));

    /* The first pass marks the cells touching a solid one, the later passes the pockets this
       leaves. Each reads the types of the pass before it, so the result does not depend on the
       order cells are visited in or on the decomposition. */
    for (PetscInt pass = 0; changed; ++pass) {
        changed = marked = 0;
        PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&old_type));
        PetscCall(DMDAVecGetArray(user->da, user->CellType, &cell_type));
        for (PetscInt k = lo[2]; k < hi[2]; ++k) {
            for (PetscInt j = lo[1]; j < hi[1]; ++j) {
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    if (!CellIsFluid(old_type[k][j][i])) continue;
                    if (pass == 0 ? CellTouchesSolid(old_type, i, j, k) : CountBlockedFaceNeighbours(old_type, i, j, k) > 3) {
                        cell_type[k][j][i] = CELL_IMMERSED_BOUNDARY;
                        changed = 1;
                        marked++;
                    }
                }
            }
        }
        PetscCall(DMDAVecRestoreArray(user->da, user->CellType, &cell_type));
        PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&old_type));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPIU_INT, MPI_MAX, PETSC_COMM_WORLD));
        if (changed) PetscCall(PublishCellTypes(user));
        LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: pass %" PetscInt_FMT " marked %" PetscInt_FMT " cell(s) %s.\n", user->simCtx->rank,
                  pass, marked, pass == 0 ? "touching a solid cell" : "in pockets");
    }
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/** @brief The root of an entry's group, shortening the path to it. */
static inline PetscInt FindGroupRoot(PetscInt *parent, PetscInt entry)
{
    while (parent[entry] != entry) { parent[entry] = parent[parent[entry]]; entry = parent[entry]; }
    return entry;
}

/**
 * @brief Implementation of \ref CheckFluidIsConnected().
 * @details Each rank groups its connected fluid cells, then the ranks exchange the lowest cell
 *          number of each group across their seams until none changes: groups that touch end with
 *          the same number.
 * @see CheckFluidIsConnected()
 */
PetscErrorCode CheckFluidIsConnected(UserCtx *user)
{
    const DMDALocalInfo info = user->info;
    const PetscInt      extent[3] = {info.mx, info.my, info.mz};
    const PetscReal  ***cell_type = NULL, ***seen = NULL;
    PetscReal        ***number = NULL, *lowest = NULL;
    PetscInt            lo[3], hi[3], owned[3], *parent = NULL, changed = 1;
    PetscBool           periodic[3];
    PetscReal           first[2];
    PetscInt64          cells[2] = {0, 0};
    Vec                 group, lgroup;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    GetOwnedInteriorCellBounds(&info, lo, hi);
    for (int axis = 0; axis < 3; ++axis) owned[axis] = PetscMax(hi[axis] - lo[axis], 0);
    PetscCall(PetscMalloc2(owned[0] * owned[1] * owned[2], &parent, owned[0] * owned[1] * owned[2], &lowest));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
#define GROUP_ENTRY(i, j, k) ((((k) - lo[2]) * owned[1] + ((j) - lo[1])) * owned[0] + ((i) - lo[0]))
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const PetscInt entry = GROUP_ENTRY(i, j, k), below[3][3] = {{i - 1, j, k}, {i, j - 1, k}, {i, j, k - 1}};
                parent[entry] = entry;
                lowest[entry] = ((PetscReal)k * extent[1] + j) * extent[0] + i;
                if (!CellIsFluid(cell_type[k][j][i])) continue;
                for (int axis = 0; axis < 3; ++axis) {
                    const PetscInt *neighbour = below[axis];
                    if (neighbour[axis] < lo[axis] || !CellIsFluid(cell_type[neighbour[2]][neighbour[1]][neighbour[0]])) continue;
                    const PetscInt neighbour_root = FindGroupRoot(parent, GROUP_ENTRY(neighbour[0], neighbour[1], neighbour[2]));
                    const PetscInt entry_root = FindGroupRoot(parent, entry);
                    parent[PetscMax(neighbour_root, entry_root)] = PetscMin(neighbour_root, entry_root);
                }
            }
        }
    }
    PetscCall(DMGetGlobalVector(user->da, &group));
    PetscCall(DMGetLocalVector(user->da, &lgroup));
    while (changed) {
        changed = 0;
        PetscCall(VecSet(group, -1.0));
        PetscCall(DMDAVecGetArray(user->da, group, &number));
        for (PetscInt k = lo[2]; k < hi[2]; ++k)
            for (PetscInt j = lo[1]; j < hi[1]; ++j)
                for (PetscInt i = lo[0]; i < hi[0]; ++i)
                    if (CellIsFluid(cell_type[k][j][i])) number[k][j][i] = lowest[FindGroupRoot(parent, GROUP_ENTRY(i, j, k))];
        PetscCall(DMDAVecRestoreArray(user->da, group, &number));
        PetscCall(DMGlobalToLocal(user->da, group, INSERT_VALUES, lgroup));
        PetscCall(DMDAVecGetArrayRead(user->da, lgroup, (void *)&seen));
        for (PetscInt k = lo[2]; k < hi[2]; ++k) {
            for (PetscInt j = lo[1]; j < hi[1]; ++j) {
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    if (!CellIsFluid(cell_type[k][j][i])) continue;
                    PetscReal *mine = &lowest[FindGroupRoot(parent, GROUP_ENTRY(i, j, k))];
                    for (int side = 0; side < 6; ++side) {
                        const int axis = side / 2;
                        PetscInt  neighbour[3] = {i, j, k};
                        neighbour[axis] += (side % 2) ? 1 : -1;
                        /* Across a periodic seam the neighbour is the wrapped ghost of the cell at
                           the other end: index -2 is the last cell, extent + 1 the first. */
                        if (periodic[axis] && neighbour[axis] == 0) neighbour[axis] = -2;
                        else if (periodic[axis] && neighbour[axis] == extent[axis] - 1) neighbour[axis] = extent[axis] + 1;
                        const PetscReal theirs = seen[neighbour[2]][neighbour[1]][neighbour[0]];
                        if (theirs >= 0.0 && theirs < *mine) { *mine = theirs; changed = 1; }
                    }
                }
            }
        }
        PetscCall(DMDAVecRestoreArrayRead(user->da, lgroup, (void *)&seen));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPIU_INT, MPI_MAX, PETSC_COMM_WORLD));
    }

    /* The two lowest group numbers, and how many cells the first group and all others hold. */
    for (int region = 0; region < 2; ++region) {
        first[region] = PETSC_MAX_REAL;
        for (PetscInt k = lo[2]; k < hi[2]; ++k) {
            for (PetscInt j = lo[1]; j < hi[1]; ++j) {
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    if (!CellIsFluid(cell_type[k][j][i])) continue;
                    const PetscReal value = lowest[FindGroupRoot(parent, GROUP_ENTRY(i, j, k))];
                    if (region == 1) cells[value == first[0] ? 0 : 1]++;
                    if (region == 0 || value != first[0]) first[region] = PetscMin(first[region], value);
                }
            }
        }
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &first[region], 1, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD));
    }
#undef GROUP_ENTRY
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, cells, 2, MPIU_INT64, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMRestoreLocalVector(user->da, &lgroup));
    PetscCall(DMRestoreGlobalVector(user->da, &group));
    PetscCall(PetscFree2(parent, lowest));

    PetscCheck(cells[0] > 0, PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT,
               "The immersed bodies leave no fluid cell in block %" PetscInt_FMT ". Check each body's fluid_side, "
               "scale and transforms.", user->_this);
    if (cells[1] > 0) {
        /* Name a cell of the smaller part, which is the one a user has to find. */
        const PetscInt64 at = (PetscInt64)first[cells[0] < cells[1] ? 0 : 1];
        SETERRQ(PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT,
                "The immersed bodies cut block %" PetscInt_FMT " into fluid regions that do not connect: %" PetscInt64_FMT
                " cell(s) are separate from the other %" PetscInt64_FMT ", one of them cell (%d, %d, %d). The pressure "
                "cannot be solved in both. Close the gap, or refine the grid there.", user->_this,
                PetscMin(cells[0], cells[1]), PetscMax(cells[0], cells[1]),
                (int)(at % extent[0]), (int)(at / extent[0] % extent[1]), (int)(at / extent[0] / extent[1]));
    }
    LOG_ALLOW(GLOBAL, LOG_DEBUG, "Block %" PetscInt_FMT ": %" PetscInt64_FMT " fluid cells in one connected region.\n",
              user->_this, cells[0]);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref RestrictCellTypes().
 * @see RestrictCellTypes()
 */
PetscErrorCode RestrictCellTypes(UserCtx *fine, UserCtx *coarse)
{
    const PetscInt     ia = coarse->isc ? 0 : 1, ja = coarse->jsc ? 0 : 1, ka = coarse->ksc ? 0 : 1;
    const PetscReal ***fine_type = NULL, ***old_type = NULL;
    PetscReal       ***cell_type = NULL;
    PetscInt           lo[3], hi[3], blocked_cells = 0, enclosed_cells = 0;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetOwnedInteriorCellBounds(&coarse->info, lo, hi);
    PetscCall(VecSet(coarse->CellType, CELL_FLUID));
    PetscCall(DMDAVecGetArrayRead(fine->da, fine->lCellType, (void *)&fine_type));
    PetscCall(DMDAVecGetArray(coarse->da, coarse->CellType, &cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const PetscInt ih = coarse->isc ? i : 2 * i, jh = coarse->jsc ? j : 2 * j, kh = coarse->ksc ? k : 2 * k;
                PetscBool      blocked = PETSC_TRUE;
                for (PetscInt kk = kh - ka; kk <= kh; ++kk)
                    for (PetscInt jj = jh - ja; jj <= jh; ++jj)
                        for (PetscInt ii = ih - ia; ii <= ih; ++ii)
                            if (CellIsFluid(fine_type[kk][jj][ii])) blocked = PETSC_FALSE;
                if (blocked) { cell_type[k][j][i] = CELL_SOLID; blocked_cells++; }
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(coarse->da, coarse->CellType, &cell_type));
    PetscCall(DMDAVecRestoreArrayRead(fine->da, fine->lCellType, (void *)&fine_type));
    PetscCall(PublishCellTypes(coarse));

    /* A coarse cell shut in on all six sides has no equation linking it to the rest. */
    PetscCall(DMDAVecGetArrayRead(coarse->da, coarse->lCellType, (void *)&old_type));
    PetscCall(DMDAVecGetArray(coarse->da, coarse->CellType, &cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i)
                if (CellIsFluid(old_type[k][j][i]) && CountBlockedFaceNeighbours(old_type, i, j, k) == 6) {
                    cell_type[k][j][i] = CELL_SOLID;
                    enclosed_cells++;
                }
    PetscCall(DMDAVecRestoreArray(coarse->da, coarse->CellType, &cell_type));
    PetscCall(DMDAVecRestoreArrayRead(coarse->da, coarse->lCellType, (void *)&old_type));
    PetscCall(PublishCellTypes(coarse));
    LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: level %" PetscInt_FMT " has %" PetscInt_FMT " blocked cell(s) and %" PetscInt_FMT
              " shut in by them.\n", coarse->simCtx->rank, coarse->thislevel, blocked_cells, enclosed_cells);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/* ------------------------------------------------------------------------- */
/*                        Cells next to a body: donors                       */
/* ------------------------------------------------------------------------- */

/** @brief Where a ray from `origin` along `direction` crosses a triangle: the corners' weights. @return Whether it does, ahead of the origin. */
static inline PetscBool RayCrossesTriangle(Cmpnts origin, Cmpnts direction, const Cmpnts corner[3], PetscReal weight[3])
{
    const Cmpnts    first_side = Difference(corner[1], corner[0]), second_side = Difference(corner[2], corner[0]);
    const Cmpnts    direction_product = CrossProduct(direction, second_side), from_corner = Difference(origin, corner[0]), corner_product = CrossProduct(from_corner, first_side);
    const PetscReal determinant = DotProduct(first_side, direction_product);
    /* A crossing on an edge shared by two triangles must not be missed by both, nor one along a
       domain face by the round-off in the normal of a cell very near the wall. */
    const PetscReal slack = 1.0e-6;

    if (determinant == 0.0) return PETSC_FALSE;
    weight[1] = DotProduct(from_corner, direction_product) / determinant;
    weight[2] = DotProduct(direction, corner_product) / determinant;
    weight[0] = 1.0 - weight[1] - weight[2];
    if (weight[0] < -slack || weight[1] < -slack || weight[2] < -slack) return PETSC_FALSE;
    return (PetscBool)(DotProduct(second_side, corner_product) / determinant > 0.0);
}

/**
 * @brief Choose the donors of one cell next to a body and set its donor distance.
 * @details The 26 neighbours form a box with nine centres on each of its six sides, four
 *          quadrilaterals a side. Each quadrilateral is tried cut along either diagonal, and of
 *          the triangles the normal crosses the one with the fewest solid corners, then the
 *          fewest that are themselves next to a body, is used.
 */
static PetscErrorCode ChooseDonors(const UserCtx *user, const Cmpnts ***cent, const PetscReal ***cell_type,
                                   const PetscReal ***distance, struct ImmersedBoundaryCell *cell)
{
    static const PetscInt cuts[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 1, 3}, {1, 2, 3}};
    const PetscReal       negligible_weight = 1.0e-6; /* A weight this small does not count as using the corner. */
    const PetscInt        extent[3] = {user->info.mx, user->info.my, user->info.mz};
    const PetscInt        cell_index[3] = {cell->i, cell->j, cell->k};
    const Cmpnts          centre = cent[cell->k][cell->j][cell->i];
    PetscInt              best_score = PETSC_MAX_INT;
    PetscInt              donor[3][3] = {{0}};
    PetscReal             donor_weight[3] = {0.0, 0.0, 0.0};
    PetscBool             periodic[3], usable[3][3];

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    /* The dummy cells of a non-periodic axis have no centre, so nothing beyond a domain face is a donor. */
    for (int axis = 0; axis < 3; ++axis)
        for (PetscInt offset = -1; offset <= 1; ++offset)
            usable[axis][offset + 1] = (PetscBool)(periodic[axis] || (cell_index[axis] + offset >= 1 &&
                                                                      cell_index[axis] + offset <= extent[axis] - 2));

    for (int side = 0; side < 6; ++side) {
        const int      normal_axis = side / 2, first_axis = (normal_axis + 1) % 3, second_axis = (normal_axis + 2) % 3;
        const PetscInt outward = (side % 2) ? 1 : -1;
        if (!usable[normal_axis][outward + 1]) continue;
        for (PetscInt first = -1; first <= 0; ++first) {
            for (PetscInt second = -1; second <= 0; ++second) {
                const PetscInt around[4][2] = {{first, second}, {first + 1, second}, {first + 1, second + 1}, {first, second + 1}};
                PetscInt       corner[4][3];
                if (!usable[first_axis][first + 1] || !usable[first_axis][first + 2] ||
                    !usable[second_axis][second + 1] || !usable[second_axis][second + 2]) continue;
                for (int vertex = 0; vertex < 4; ++vertex) {
                    corner[vertex][normal_axis] = cell_index[normal_axis] + outward;
                    corner[vertex][first_axis] = cell_index[first_axis] + around[vertex][0];
                    corner[vertex][second_axis] = cell_index[second_axis] + around[vertex][1];
                }
                for (int cut = 0; cut < 4; ++cut) {
                    Cmpnts    triangle[3];
                    PetscReal weight[3];
                    PetscInt  score = 0;
                    for (int vertex = 0; vertex < 3; ++vertex) {
                        const PetscInt *index = corner[cuts[cut][vertex]];
                        triangle[vertex] = cent[index[2]][index[1]][index[0]];
                    }
                    if (!RayCrossesTriangle(centre, cell->normal, triangle, weight)) continue;
                    for (int vertex = 0; vertex < 3; ++vertex) {
                        const PetscInt *index = corner[cuts[cut][vertex]];
                        if (weight[vertex] <= negligible_weight) continue;
                        if (CellIsSolid(cell_type[index[2]][index[1]][index[0]])) score += 4;
                        else if (CellIsImmersedBoundary(cell_type[index[2]][index[1]][index[0]])) score += 1;
                    }
                    if (score >= best_score) continue;
                    best_score = score;
                    for (int vertex = 0; vertex < 3; ++vertex) {
                        donor_weight[vertex] = PetscMax(weight[vertex], 0.0);
                        for (int axis = 0; axis < 3; ++axis) donor[vertex][axis] = corner[cuts[cut][vertex]][axis];
                    }
                }
            }
        }
    }

    {
        PetscReal total_weight = 0.0;
        Cmpnts    donor_point = {0.0, 0.0, 0.0};
        cell->num_donors = 0;
        for (int vertex = 0; best_score < PETSC_MAX_INT && vertex < 3; ++vertex) {
            const PetscInt *index = donor[vertex];
            if (CellIsSolid(cell_type[index[2]][index[1]][index[0]]) && donor_weight[vertex] > negligible_weight) continue;
            for (int axis = 0; axis < 3; ++axis) cell->donor_cells[cell->num_donors][axis] = index[axis];
            cell->donor_weights[cell->num_donors++] = donor_weight[vertex];
            total_weight += donor_weight[vertex];
        }
        if (total_weight <= 3.0 * negligible_weight) cell->num_donors = 0;
        for (PetscInt n = 0; n < cell->num_donors; ++n) {
            const PetscInt *index = cell->donor_cells[n];
            cell->donor_weights[n] /= total_weight;
            donor_point = AddScaled(donor_point, cell->donor_weights[n], cent[index[2]][index[1]][index[0]]);
        }
        if (cell->num_donors > 0) cell->donor_distance = DotProduct(Difference(donor_point, cell->surface_point), cell->normal);
    }

    /* The normal leaves through a domain face or meets only solid cells: use the neighbour
       farthest from the bodies, at its own distance. */
    if (cell->num_donors == 0) {
        cell->donor_distance = 0.0;
        for (PetscInt k = cell->k - 1; k <= cell->k + 1; ++k) {
            for (PetscInt j = cell->j - 1; j <= cell->j + 1; ++j) {
                for (PetscInt i = cell->i - 1; i <= cell->i + 1; ++i) {
                    if ((i == cell->i && j == cell->j && k == cell->k) || !usable[0][i - cell->i + 1] ||
                        !usable[1][j - cell->j + 1] || !usable[2][k - cell->k + 1]) continue;
                    if (CellIsSolid(cell_type[k][j][i]) || distance[k][j][i] <= cell->donor_distance) continue;
                    cell->num_donors = 1;
                    cell->donor_distance = distance[k][j][i];
                    cell->donor_cells[0][0] = i; cell->donor_cells[0][1] = j; cell->donor_cells[0][2] = k;
                    cell->donor_weights[0] = 1.0;
                }
            }
        }
    }
    cell->donor_distance = PetscMax(cell->donor_distance, cell->wall_distance);
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref BuildImmersedBoundaryCells().
 * @see BuildImmersedBoundaryCells()
 */
PetscErrorCode BuildImmersedBoundaryCells(UserCtx *user)
{
    SimCtx            *simCtx = user->simCtx;
    const Cmpnts    ***cent = NULL;
    const PetscReal ***cell_type = NULL, ***distance = NULL;
    PetscInt           lo[3], hi[3], count = 0;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetOwnedInteriorCellBounds(&user->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lCent, (void *)&cent));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lSurfaceDistance, (void *)&distance));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) count += CellIsImmersedBoundary(cell_type[k][j][i]);
    PetscCall(PetscFree(user->immersed_boundary_cells));
    PetscCall(PetscCalloc1(count, &user->immersed_boundary_cells));
    user->immersed_boundary_cell_count = count;
    user->immersed_surface_velocity_step = -1;
    count = 0;
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                if (!CellIsImmersedBoundary(cell_type[k][j][i])) continue;
                struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[count++];
                const Cmpnts                 zero = {0.0, 0.0, 0.0};
                struct ImmersedBody         *body;

                cell->i = i; cell->j = j; cell->k = k;
                PetscCall(FindNearestBody(simCtx, cent[k][j][i], -1, &cell->body, &cell->surface_point, &cell->wall_distance));
                /* The cell's centre is in the fluid, so the way to it from the wall is the normal into the fluid. */
                cell->normal = AddScaled(zero, 1.0 / cell->wall_distance, Difference(cent[k][j][i], cell->surface_point));
                PetscCall(ChooseDonors(user, cent, cell_type, distance, cell));
                body = &simCtx->immersedBodies[cell->body];
                body->boundary_cells++;
                if (!CellTouchesSolid(cell_type, i, j, k)) body->pocket_cells++;
                if (cell->num_donors < 3) body->reduced_donor_cells++;
            }
        }
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lSurfaceDistance, (void *)&distance));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lCent, (void *)&cent));
    LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: wall points and donors recorded for %" PetscInt_FMT " cell(s).\n", simCtx->rank, count);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref BuildImmersedBoundaryFaces().
 * @see BuildImmersedBoundaryFaces()
 */
PetscErrorCode BuildImmersedBoundaryFaces(UserCtx *user)
{
    const DMDALocalInfo info = user->info;
    const PetscInt      extent[3] = {info.mx, info.my, info.mz};
    const Cmpnts    ***metric[3] = {NULL, NULL, NULL};
    const Vec           metric_vectors[3] = {user->lCsi, user->lEta, user->lZet};
    const PetscReal  ***cell_type = NULL, ***local_body = NULL;
    PetscReal        ***global_body = NULL;
    PetscInt            lo[3], hi[3], face_count = 0, neighbour_count = 0;
    PetscBool           periodic[3];
    Vec                 body_index, local_body_index;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    GetOwnedInteriorCellBounds(&info, lo, hi);

    /* A face's boundary cell can belong to another rank, so the bodies travel as a field. */
    PetscCall(DMGetGlobalVector(user->da, &body_index));
    PetscCall(DMGetLocalVector(user->da, &local_body_index));
    PetscCall(VecSet(body_index, 0.0));
    PetscCall(DMDAVecGetArray(user->da, body_index, &global_body));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        global_body[cell->k][cell->j][cell->i] = cell->body;
    }
    PetscCall(DMDAVecRestoreArray(user->da, body_index, &global_body));
    PetscCall(DMGlobalToLocal(user->da, body_index, INSERT_VALUES, local_body_index));

    PetscCall(DMDAVecGetArrayRead(user->da, local_body_index, (void *)&local_body));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    for (int axis = 0; axis < 3; ++axis) PetscCall(DMDAVecGetArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    PetscCall(PetscFree(user->immersed_boundary_faces));
    PetscCall(PetscFree(user->immersed_neighbour_cells));
    /* The first pass counts, the second fills. */
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) {
            PetscCall(PetscMalloc1(face_count, &user->immersed_boundary_faces));
            PetscCall(PetscMalloc1(neighbour_count, &user->immersed_neighbour_cells));
            user->immersed_boundary_face_count = face_count;
            user->immersed_neighbour_cell_count = neighbour_count;
            face_count = neighbour_count = 0;
        }
        for (PetscInt k = lo[2]; k < hi[2]; ++k) {
            for (PetscInt j = lo[1]; j < hi[1]; ++j) {
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    const PetscInt  cell[3] = {i, j, k};
                    const PetscBool is_fluid = CellIsFluid(cell_type[k][j][i]);

                    if (is_fluid && (CellIsImmersedBoundary(cell_type[k][j][i - 1]) || CellIsImmersedBoundary(cell_type[k][j][i + 1]) ||
                                     CellIsImmersedBoundary(cell_type[k][j - 1][i]) || CellIsImmersedBoundary(cell_type[k][j + 1][i]) ||
                                     CellIsImmersedBoundary(cell_type[k - 1][j][i]) || CellIsImmersedBoundary(cell_type[k + 1][j][i]))) {
                        if (pass == 1) for (int axis = 0; axis < 3; ++axis) user->immersed_neighbour_cells[neighbour_count][axis] = cell[axis];
                        neighbour_count++;
                    }
                    for (int axis = 0; axis < 3; ++axis) {
                        PetscInt        next[3] = {i, j, k};
                        PetscReal       next_type;
                        next[axis]++;
                        if (!periodic[axis] && next[axis] == extent[axis] - 1) continue;
                        next_type = cell_type[next[2]][next[1]][next[0]];
                        if (!CellIsImmersedBoundary(cell_type[k][j][i]) && !CellIsImmersedBoundary(next_type)) continue;
                        if (pass == 1) {
                            struct ImmersedBoundaryFace *face = &user->immersed_boundary_faces[face_count];
                            const Cmpnts                 area_vector = metric[axis][k][j][i];

                            /* Past the seam of a periodic axis is the wrapped ghost of the first cell. */
                            if (next[axis] == extent[axis] - 1) next[axis] = extent[axis] + 1;
                            face->i = i; face->j = j; face->k = k; face->axis = axis;
                            face->body = (PetscInt)(CellIsImmersedBoundary(cell_type[k][j][i]) ? local_body[k][j][i]
                                                                                               : local_body[next[2]][next[1]][next[0]]);
                            face->into_body = is_fluid ? 1 : (CellIsFluid(next_type) ? -1 : 0);
                            face->area = PetscSqrtReal(DotProduct(area_vector, area_vector));
                            if (face->into_body) user->simCtx->immersedBodies[face->body].flux_area += face->area;
                        }
                        face_count++;
                    }
                }
            }
        }
    }
    for (int axis = 0; axis < 3; ++axis) PetscCall(DMDAVecRestoreArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->da, local_body_index, (void *)&local_body));
    PetscCall(DMRestoreLocalVector(user->da, &local_body_index));
    PetscCall(DMRestoreGlobalVector(user->da, &body_index));
    LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: %" PetscInt_FMT " face(s) of boundary cells, beside %" PetscInt_FMT " fluid cell(s).\n",
              user->simCtx->rank, face_count, neighbour_count);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/* ------------------------------------------------------------------------- */
/*                       Velocity and fluxes at the bodies                   */
/* ------------------------------------------------------------------------- */

/**
 * @brief Implementation of \ref ZeroImmersedBodyVelocity().
 * @see ZeroImmersedBodyVelocity()
 */
PetscErrorCode ZeroImmersedBodyVelocity(UserCtx *user, Vec ucont, Vec ucat)
{
    const DMDALocalInfo info = user->info;
    const PetscReal  ***cell_type = NULL;
    Cmpnts           ***flux = NULL, ***velocity = NULL;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecGetArray(user->fda, ucont, &flux));
    if (ucat) PetscCall(DMDAVecGetArray(user->fda, ucat, &velocity));
    for (PetscInt k = info.zs; k < PetscMin(info.zs + info.zm, info.mz - 1); ++k) {
        for (PetscInt j = info.ys; j < PetscMin(info.ys + info.ym, info.my - 1); ++j) {
            for (PetscInt i = info.xs; i < PetscMin(info.xs + info.xm, info.mx - 1); ++i) {
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 0)) flux[k][j][i].x = 0.0;
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 1)) flux[k][j][i].y = 0.0;
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 2)) flux[k][j][i].z = 0.0;
                if (velocity && !CellIsFluid(cell_type[k][j][i])) velocity[k][j][i].x = velocity[k][j][i].y = velocity[k][j][i].z = 0.0;
            }
        }
    }
    if (ucat) PetscCall(DMDAVecRestoreArray(user->fda, ucat, &velocity));
    PetscCall(DMDAVecRestoreArray(user->fda, ucont, &flux));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    LOG_ALLOW(GLOBAL, LOG_DEBUG, "Block %" PetscInt_FMT ": velocity zeroed in the cells that are not fluid and on their faces.\n", user->_this);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/** @brief Refresh a cell field's ghosts, with the duplicate planes of periodic axes, after its cells were set. */
static PetscErrorCode RefreshCellField(UserCtx *user, FieldId field_id)
{
    PetscBool periodic[3];

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    if (periodic[0] || periodic[1] || periodic[2]) PetscCall(SynchronizePeriodicCellFields(user, 1, &field_id));
    else PetscCall(UpdateLocalGhosts(user, field_id));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Recompute `Ucat` from the fluxes in `lUcont`: in the boundary cells this rank owns, or in the
 *        fluid cells beside them.
 */
static PetscErrorCode RecomputeVelocityFromFluxes(UserCtx *user, PetscBool in_boundary_cells)
{
    const Cmpnts cell_centre = {0.5, 0.5, 0.5};
    Cmpnts    ***ucont = NULL, ***csi = NULL, ***eta = NULL, ***zet = NULL, ***ucat = NULL;
    const PetscInt count = in_boundary_cells ? user->immersed_boundary_cell_count : user->immersed_neighbour_cell_count;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lCsi, &csi));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lEta, &eta));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lZet, &zet));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    for (PetscInt n = 0; n < count; ++n) {
        const PetscInt i = in_boundary_cells ? user->immersed_boundary_cells[n].i : user->immersed_neighbour_cells[n][0];
        const PetscInt j = in_boundary_cells ? user->immersed_boundary_cells[n].j : user->immersed_neighbour_cells[n][1];
        const PetscInt k = in_boundary_cells ? user->immersed_boundary_cells[n].k : user->immersed_neighbour_cells[n][2];
        PetscCall(ContravariantToCartesianInCell(ucont, csi, eta, zet, i, j, k, cell_centre, &ucat[k][j][i]));
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lZet, &zet));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lEta, &eta));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lCsi, &csi));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcont, &ucont));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief A body's surface velocity at a point and physical time, both the point and the result in solver units. */
static PetscErrorCode EvaluateSurfaceVelocity(const SimCtx *simCtx, const struct ImmersedBody *body, Cmpnts point,
                                              PetscReal physical_time, Cmpnts *velocity)
{
    const Cmpnts zero = {0.0, 0.0, 0.0};
    PetscReal    values[PICURV_SOURCE_VAR_COUNT] = {0.0};

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PicurvSourceSetVariables(values, point, zero, zero, simCtx->scaling.L_ref);
    values[PICURV_SOURCE_VAR_T] = physical_time;
    PetscCall(PicurvVelocitySourceEvaluate(&body->surface_velocity, values, NULL, NULL, velocity));
    *velocity = AddScaled(zero, 1.0 / simCtx->scaling.U_ref, *velocity);
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Evaluate each body's surface velocity, and the gradient its shear needs, at the surface points of the boundary cells this rank owns.
 * @details Done once, and again on each new step where it depends on time. A body does not move,
 *          so a velocity that would carry its surface through itself is refused; the small normal
 *          part a faceted surface leaves is removed with the body's net flux.
 */
static PetscErrorCode UpdateSurfaceVelocity(UserCtx *user)
{
    const SimCtx   *simCtx = user->simCtx;
    const PetscReal largest_normal_fraction = 0.2; /* Facets of 1/16 of a circle lean by this much. */
    const PetscBool first = (PetscBool)(user->immersed_surface_velocity_step < 0);
    PetscReal       physical_time;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    if (!first && user->immersed_surface_velocity_step == simCtx->step) { PROFILE_HELPER_END; PetscFunctionReturn(0); }
    PetscCall(PicurvPhysicalTime(simCtx, simCtx->ti, &physical_time));
    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        const struct ImmersedBody *body = &simCtx->immersedBodies[n];
        PetscReal                  largest[2] = {0.0, 0.0};

        if (!body->has_surface_velocity || !(first || body->surface_velocity.time_dependent)) continue;
        for (PetscInt index = 0; index < user->immersed_boundary_cell_count; ++index) {
            struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[index];
            if (cell->body != n) continue;
            PetscCall(EvaluateSurfaceVelocity(simCtx, body, cell->surface_point, physical_time, &cell->surface_velocity));
            {
                /* Central differences over the donor distance, exact where the velocity is linear, as in turning. */
                const Cmpnts zero = {0.0, 0.0, 0.0}, axes[3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
                Cmpnts       gradient = zero;
                for (int axis = 0; axis < 3; ++axis) {
                    Cmpnts ahead, behind;
                    PetscCall(EvaluateSurfaceVelocity(simCtx, body, AddScaled(cell->surface_point, cell->donor_distance, axes[axis]), physical_time, &ahead));
                    PetscCall(EvaluateSurfaceVelocity(simCtx, body, AddScaled(cell->surface_point, -cell->donor_distance, axes[axis]), physical_time, &behind));
                    gradient = AddScaled(gradient, 0.5 * DotProduct(Difference(ahead, behind), cell->normal) / cell->donor_distance, axes[axis]);
                }
                cell->surface_shear = AddScaled(gradient, -DotProduct(gradient, cell->normal), cell->normal);
            }
            largest[0] = PetscMax(largest[0], PetscAbsReal(DotProduct(cell->surface_velocity, cell->normal)));
            largest[1] = PetscMax(largest[1], PetscSqrtReal(DotProduct(cell->surface_velocity, cell->surface_velocity)));
        }
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, largest, 2, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
        PetscCheck(largest[0] <= largest_normal_fraction * largest[1], PETSC_COMM_WORLD, PETSC_ERR_USER_INPUT,
                   "Immersed body '%s': its surface velocity points through the surface, by up to %.3g m/s of %.3g m/s. "
                   "The body does not move, so the velocity must run along the surface.", body->name,
                   (double)(largest[0] * simCtx->scaling.U_ref), (double)(largest[1] * simCtx->scaling.U_ref));
        LOG_ALLOW(GLOBAL, LOG_DEBUG, "Immersed body '%s': surface speed up to %.6e at t = %.6e s.\n", body->name,
                  (double)(largest[1] * simCtx->scaling.U_ref), (double)physical_time);
    }
    user->immersed_surface_velocity_step = simCtx->step;
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief Set `Ucat` in the boundary cells from the surface velocity and the donors in `lUcat`. */
static PetscErrorCode InterpolateVelocityFromDonors(UserCtx *user)
{
    const Cmpnts ***local_ucat = NULL;
    Cmpnts       ***ucat = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, (void *)&local_ucat));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const PetscReal                    distance_ratio = cell->wall_distance / cell->donor_distance;
        Cmpnts                             donor_velocity = {0.0, 0.0, 0.0};

        if (cell->num_donors == 0) donor_velocity = cell->surface_velocity;
        for (PetscInt donor = 0; donor < cell->num_donors; ++donor) {
            const PetscInt *index = cell->donor_cells[donor];
            donor_velocity = AddScaled(donor_velocity, cell->donor_weights[donor], local_ucat[index[2]][index[1]][index[0]]);
        }
        /* Along the surface the velocity grows with distance. Into a surface at rest it grows with
           distance squared, because continuity leaves its normal derivative there zero; a surface
           velocity that varies along the surface would not, so a moving surface keeps the straight line. */
        const Cmpnts    relative_velocity = Difference(donor_velocity, cell->surface_velocity);
        const PetscReal normal_excess = user->simCtx->immersedBodies[cell->body].has_surface_velocity
                                            ? 0.0 : (distance_ratio * distance_ratio - distance_ratio) * DotProduct(relative_velocity, cell->normal);
        ucat[cell->k][cell->j][cell->i] = AddScaled(AddScaled(cell->surface_velocity, distance_ratio, relative_velocity),
                                                    normal_excess, cell->normal);
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, (void *)&local_ucat));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief Set `P` in the boundary cells to the donors' mean in `lP`: no pressure gradient along the wall normal. */
static PetscErrorCode InterpolatePressureFromDonors(UserCtx *user)
{
    const PetscReal ***local_pressure = NULL;
    PetscReal       ***pressure = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->da, user->lP, (void *)&local_pressure));
    PetscCall(DMDAVecGetArray(user->da, user->P, &pressure));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        PetscReal                          donor_pressure = 0.0;

        for (PetscInt donor = 0; donor < cell->num_donors; ++donor) {
            const PetscInt *index = cell->donor_cells[donor];
            donor_pressure += cell->donor_weights[donor] * local_pressure[index[2]][index[1]][index[0]];
        }
        pressure[cell->k][cell->j][cell->i] = donor_pressure;
    }
    PetscCall(DMDAVecRestoreArray(user->da, user->P, &pressure));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lP, (void *)&local_pressure));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief Set the flux through each face of the boundary cells from the mean of its two cells' `lUcat`. */
static PetscErrorCode SetBoundaryCellFluxes(UserCtx *user)
{
    const Vec       metric_vectors[3] = {user->lCsi, user->lEta, user->lZet};
    const Cmpnts ***metric[3] = {NULL, NULL, NULL}, ***local_ucat = NULL;
    Cmpnts       ***ucont = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    for (int axis = 0; axis < 3; ++axis) PetscCall(DMDAVecGetArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, (void *)&local_ucat));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucont, &ucont));
    for (PetscInt n = 0; n < user->immersed_boundary_face_count; ++n) {
        const struct ImmersedBoundaryFace *face = &user->immersed_boundary_faces[n];
        const PetscInt i = face->i, j = face->j, k = face->k;
        const Cmpnts   next_velocity = local_ucat[k + (face->axis == 2)][j + (face->axis == 1)][i + (face->axis == 0)];
        const Cmpnts   velocity_sum = AddScaled(local_ucat[k][j][i], 1.0, next_velocity);
        PetscScalar   *flux = &ucont[k][j][i].x;

        flux[face->axis] = 0.5 * DotProduct(velocity_sum, metric[face->axis][k][j][i]);
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, (void *)&local_ucat));
    for (int axis = 0; axis < 3; ++axis) PetscCall(DMDAVecRestoreArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref ReconstructImmersedVelocity().
 * @see ReconstructImmersedVelocity()
 */
PetscErrorCode ReconstructImmersedVelocity(UserCtx *user, PetscBool set_fluxes)
{
    const FieldId staggered_fields[] = {FIELD_ID_UCONT};

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(UpdateSurfaceVelocity(user));
    PetscCall(RecomputeVelocityFromFluxes(user, PETSC_TRUE));
    for (PetscInt sweep = 0; sweep < IMMERSED_VELOCITY_SWEEPS; ++sweep) {
        PetscCall(RefreshCellField(user, FIELD_ID_UCAT));
        PetscCall(InterpolateVelocityFromDonors(user));
        if (set_fluxes) {
            PetscCall(RefreshCellField(user, FIELD_ID_UCAT));
            PetscCall(SetBoundaryCellFluxes(user));
            PetscCall(SynchronizePeriodicStaggeredFields(user, 1, staggered_fields));
            PetscCall(RecomputeVelocityFromFluxes(user, PETSC_FALSE));
        } else {
            PetscCall(InterpolatePressureFromDonors(user));
            PetscCall(RefreshCellField(user, FIELD_ID_P));
        }
    }
    LOG_ALLOW(GLOBAL, LOG_TRACE, "Block %" PetscInt_FMT ": velocity set in the cells next to the bodies, face fluxes %s.\n",
              user->_this, set_fluxes ? "set" : "kept");
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref BalanceImmersedBodyFlux().
 * @see BalanceImmersedBodyFlux()
 */
PetscErrorCode BalanceImmersedBodyFlux(UserCtx *user)
{
    SimCtx      *simCtx = user->simCtx;
    const PetscMPIInt body_count = (PetscMPIInt)simCtx->immersedBodyCount;
    PetscReal   *net_flux = NULL;
    Cmpnts    ***ucont = NULL;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(PetscCalloc1(body_count, &net_flux));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucont, &ucont));
    for (PetscInt n = 0; n < user->immersed_boundary_face_count; ++n) {
        const struct ImmersedBoundaryFace *face = &user->immersed_boundary_faces[n];
        const PetscScalar                 *flux = &ucont[face->k][face->j][face->i].x;
        net_flux[face->body] += face->into_body * flux[face->axis];
    }
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, net_flux, body_count, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
    for (PetscInt n = 0; n < user->immersed_boundary_face_count; ++n) {
        const struct ImmersedBoundaryFace *face = &user->immersed_boundary_faces[n];
        const PetscReal                    flux_area = simCtx->immersedBodies[face->body].flux_area;
        PetscScalar                       *flux = &ucont[face->k][face->j][face->i].x;
        if (face->into_body) flux[face->axis] -= face->into_body * net_flux[face->body] * face->area / flux_area;
    }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucont, &ucont));
    for (PetscInt n = 0; n < body_count; ++n) {
        simCtx->immersedBodies[n].net_flux = net_flux[n];
        LOG_ALLOW(GLOBAL, LOG_DEBUG, "Immersed body '%s': removed a net flux of %.6e over an area of %.6e.\n",
                  simCtx->immersedBodies[n].name, (double)net_flux[n], (double)simCtx->immersedBodies[n].flux_area);
    }
    PetscCall(PetscFree(net_flux));
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/* ------------------------------------------------------------------------- */
/*                            Force on the bodies                            */
/* ------------------------------------------------------------------------- */

/** @brief A triangle being cut into pieces. */
typedef struct SurfacePiece {
    Cmpnts    corner[3];
    PetscBool clear_of_bodies; /**< No other body covers any of it. */
} SurfacePiece;

/** @brief The centroid of a piece. */
static inline Cmpnts PieceCentre(const SurfacePiece *piece)
{
    const Cmpnts *corner = piece->corner;

    return AddScaled(corner[0], 1.0 / 3.0, AddScaled(Difference(corner[1], corner[0]), 1.0, Difference(corner[2], corner[0])));
}

/** @brief Cut a piece across its longest edge into two. */
static inline void HalvePiece(const SurfacePiece *piece, int longest_edge, SurfacePiece halves[2])
{
    const Cmpnts start = piece->corner[longest_edge], end = piece->corner[(longest_edge + 1) % 3];
    const Cmpnts opposite = piece->corner[(longest_edge + 2) % 3], middle = AddScaled(start, 0.5, Difference(end, start));

    halves[0].clear_of_bodies = halves[1].clear_of_bodies = piece->clear_of_bodies;
    halves[0].corner[0] = start; halves[0].corner[1] = middle; halves[0].corner[2] = opposite;
    halves[1].corner[0] = middle; halves[1].corner[1] = end; halves[1].corner[2] = opposite;
}

/**
 * @brief Keep the part of a convex polygon on the side of a plane its normal points to.
 * @details The polygon array must have room for one corner more.
 */
static inline void ClipPolygon(Cmpnts *polygon, int *corners, Cmpnts plane_point, Cmpnts plane_normal)
{
    Cmpnts kept[12];
    int    count = 0;

    for (int n = 0; n < *corners; ++n) {
        const Cmpnts    here = polygon[n], next = polygon[(n + 1) % *corners];
        const PetscReal height = DotProduct(Difference(here, plane_point), plane_normal);
        const PetscReal next_height = DotProduct(Difference(next, plane_point), plane_normal);

        if (height >= 0.0) kept[count++] = here;
        if ((height > 0.0 && next_height < 0.0) || (height < 0.0 && next_height > 0.0))
            kept[count++] = AddScaled(here, height / (height - next_height), Difference(next, here));
    }
    for (int n = 0; n < count; ++n) polygon[n] = kept[n];
    *corners = count;
}

/**
 * @brief The nearest of a rank's boundary cells of one body to a location, by surface point.
 * @details The cells are ordered by one coordinate of their surface points, and the walk away from
 *          the location's own stops where that alone is farther than the best. Of equally near
 *          cells the one with the lowest number in the grid is used.
 * @param[in]  cells       The rank's boundary cells.
 * @param[in]  count       How many belong to the body.
 * @param[in]  order_axis  The coordinate that orders them: 0 is x, 1 is y, 2 is z.
 * @param[in]  coordinates Their surface points' values of it, ascending.
 * @param[in]  cell_order  Their entries in @p cells, in that order.
 * @param[in]  info        Layout that numbers the cells.
 * @param[in]  location    Query location.
 * @param[out] nearest     Entry in @p cells, or -1 without cells.
 * @param[out] distance_squared Squared distance to its surface point.
 * @param[out] grid_number Its number in the grid.
 */
static PetscErrorCode FindNearestBoundaryCell(const struct ImmersedBoundaryCell *cells, PetscInt count, PetscInt order_axis, const PetscReal *coordinates,
                                              const PetscInt *cell_order, const DMDALocalInfo *info, Cmpnts location,
                                              PetscInt *nearest, PetscReal *distance_squared, PetscInt64 *grid_number)
{
    PetscInt first_above = 0, end = count;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    *nearest = -1;
    *distance_squared = PETSC_MAX_REAL;
    *grid_number = PETSC_INT64_MAX;
    while (first_above < end) {
        const PetscInt middle = (first_above + end) / 2;
        if (coordinates[middle] < Component(location, order_axis)) first_above = middle + 1;
        else end = middle;
    }
    for (int step = -1; step <= 1; step += 2) {
        for (PetscInt n = (step < 0) ? first_above - 1 : first_above; n >= 0 && n < count; n += step) {
            const struct ImmersedBoundaryCell *cell = &cells[cell_order[n]];
            const Cmpnts                       offset = Difference(cell->surface_point, location);
            const PetscReal                    squared = DotProduct(offset, offset);
            const PetscInt64                   number = cell->i + (PetscInt64)info->mx * (cell->j + (PetscInt64)info->my * cell->k);

            if (PetscSqr(Component(offset, order_axis)) > *distance_squared) break;
            if (squared > *distance_squared || (squared == *distance_squared && number > *grid_number)) continue;
            *distance_squared = squared; *grid_number = number; *nearest = cell_order[n];
        }
    }
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref BuildImmersedSurfacePatches().
 * @details Every rank cuts the same pieces, and the rank that owns the nearest cell of a finished
 *          one records it, so the pieces do not depend on the decomposition.
 * @see BuildImmersedSurfacePatches()
 */
PetscErrorCode BuildImmersedSurfacePatches(UserCtx *user)
{
    SimCtx            *simCtx = user->simCtx;
    const PetscInt     extent[3] = {user->info.mx, user->info.my, user->info.mz};
    const Vec          metric_vectors[3] = {user->lCsi, user->lEta, user->lZet};
    const Vec          face_centre_vectors[3] = {user->lCentx, user->lCenty, user->lCentz};
    const Cmpnts    ***metric[3] = {NULL, NULL, NULL}, ***face_centre[3] = {NULL, NULL, NULL};
    const PetscReal ***inverse_volume = NULL;
    PetscReal         *coordinates = NULL;
    PetscInt          *cell_order = NULL, capacity = 0, patch_count = 0;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(PetscFree(user->immersed_surface_patches));
    PetscCall(PetscMalloc2(user->immersed_boundary_cell_count, &coordinates, user->immersed_boundary_cell_count, &cell_order));
    for (int axis = 0; axis < 3; ++axis) {
        PetscCall(DMDAVecGetArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
        PetscCall(DMDAVecGetArrayRead(user->fda, face_centre_vectors[axis], (void *)&face_centre[axis]));
    }
    PetscCall(DMDAVecGetArrayRead(user->da, user->lAj, (void *)&inverse_volume));

    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        struct ImmersedBody   *body = &simCtx->immersedBodies[n];
        const ImmersedSurface *surface = &body->surface;
        const PetscInt         first_patch = patch_count;
        PetscInt               cell_count = 0, order_axis = 0, piece_count = surface->num_triangles;
        PetscReal              area = 0.0, least[3] = {PETSC_MAX_REAL, PETSC_MAX_REAL, PETSC_MAX_REAL};
        PetscReal              greatest[3] = {PETSC_MIN_REAL, PETSC_MIN_REAL, PETSC_MIN_REAL};
        SurfacePiece          *pieces = NULL;

        for (PetscInt index = 0; index < user->immersed_boundary_cell_count; ++index) {
            const Cmpnts surface_point = user->immersed_boundary_cells[index].surface_point;
            if (user->immersed_boundary_cells[index].body != n) continue;
            for (PetscInt axis = 0; axis < 3; ++axis) {
                least[axis] = PetscMin(least[axis], Component(surface_point, axis));
                greatest[axis] = PetscMax(greatest[axis], Component(surface_point, axis));
            }
            cell_order[cell_count++] = index;
        }
        /* The search is quick only along an axis the cells spread over, which a thin periodic span is not. */
        for (PetscInt axis = 1; axis < 3; ++axis)
            if (greatest[axis] - least[axis] > greatest[order_axis] - least[order_axis]) order_axis = axis;
        for (PetscInt index = 0; index < cell_count; ++index)
            coordinates[index] = Component(user->immersed_boundary_cells[cell_order[index]].surface_point, order_axis);
        if (cell_count > 0) PetscCall(PetscSortRealWithArrayInt(cell_count, coordinates, cell_order));
        PetscCall(PetscMalloc1(piece_count, &pieces));
        for (PetscInt t = 0; t < piece_count; ++t) {
            pieces[t].clear_of_bodies = (PetscBool)(simCtx->immersedBodyCount == 1);
            for (int c = 0; c < 3; ++c) pieces[t].corner[c] = surface->vertices[surface->triangles[t][c]];
        }

        while (piece_count > 0) {
            SurfacePiece *next_pieces = NULL;
            PetscInt      next_count = 0, *nearest = NULL;
            PetscReal    *distance_squared = NULL, *least_distance = NULL, *cell_size = NULL;
            PetscInt64   *grid_number = NULL, *least_number = NULL;
            PetscMPIInt   reduce_count;

            PetscCall(PetscMPIIntCast(2 * piece_count, &reduce_count));
            reduce_count /= 2;
            PetscCall(PetscMalloc1(2 * piece_count, &next_pieces));
            PetscCall(PetscMalloc6(piece_count, &nearest, piece_count, &distance_squared, piece_count, &least_distance,
                                   2 * piece_count, &cell_size, piece_count, &grid_number, piece_count, &least_number));
            for (PetscInt p = 0; p < piece_count; ++p) {
                const Cmpnts centre = PieceCentre(&pieces[p]);
                PetscCall(FindNearestBoundaryCell(user->immersed_boundary_cells, cell_count, order_axis, coordinates, cell_order, &user->info,
                                                  centre, &nearest[p], &distance_squared[p], &grid_number[p]));
            }
            PetscCallMPI(MPI_Allreduce(distance_squared, least_distance, reduce_count, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD));
            for (PetscInt p = 0; p < piece_count; ++p)
                if (distance_squared[p] > least_distance[p]) grid_number[p] = PETSC_INT64_MAX;
            PetscCallMPI(MPI_Allreduce(grid_number, least_number, reduce_count, MPIU_INT64, MPI_MIN, PETSC_COMM_WORLD));
            for (PetscInt p = 0; p < piece_count; ++p) {
                cell_size[2 * p] = cell_size[2 * p + 1] = 0.0;
                if (nearest[p] < 0 || grid_number[p] != least_number[p]) { nearest[p] = -1; continue; }
                {
                    /* The cell's thinnest and thickest extent: its volume over its largest and smallest face. */
                    const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[nearest[p]];
                    PetscReal largest_face = 0.0, smallest_face = PETSC_MAX_REAL;
                    for (int axis = 0; axis < 3; ++axis) {
                        const Cmpnts    face = metric[axis][cell->k][cell->j][cell->i];
                        const PetscReal face_area = PetscSqrtReal(DotProduct(face, face));
                        largest_face = PetscMax(largest_face, face_area);
                        smallest_face = PetscMin(smallest_face, face_area);
                    }
                    cell_size[2 * p] = 1.0 / (inverse_volume[cell->k][cell->j][cell->i] * largest_face);
                    cell_size[2 * p + 1] = 1.0 / (inverse_volume[cell->k][cell->j][cell->i] * smallest_face);
                }
            }
            PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, cell_size, 2 * reduce_count, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));

            for (PetscInt p = 0; p < piece_count; ++p) {
                PetscReal longest = 0.0;
                int       longest_edge = 0;

                for (int edge = 0; edge < 3; ++edge) {
                    const Cmpnts    along = Difference(pieces[p].corner[(edge + 1) % 3], pieces[p].corner[edge]);
                    const PetscReal length = PetscSqrtReal(DotProduct(along, along));
                    if (length > longest) { longest = length; longest_edge = edge; }
                }
                /* Wetted surface has a boundary cell within its next cells; a piece without one lies outside the domain. */
                if (PetscSqrtReal(least_distance[p]) > longest + 3.0 * cell_size[2 * p + 1]) continue;
                if (!pieces[p].clear_of_bodies) {
                    /* The signed distance changes by no more than the way moved, so from the centre it settles the
                       whole piece where it exceeds the longest edge; the last pieces go by their centre. */
                    PetscInt  other_body;
                    Cmpnts    other_point;
                    PetscReal distance;
                    PetscCall(FindNearestBody(simCtx, PieceCentre(&pieces[p]), n, &other_body, &other_point, &distance));
                    if (distance < -longest || (distance < 0.0 && longest <= cell_size[2 * p])) continue;
                    pieces[p].clear_of_bodies = (PetscBool)(distance > longest);
                }
                if (longest > cell_size[2 * p]) {
                    HalvePiece(&pieces[p], longest_edge, &next_pieces[next_count]);
                    next_count += 2;
                    continue;
                }
                if (nearest[p] < 0) continue;
                {
                    const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[nearest[p]];
                    const PetscInt               cell_index[3] = {cell->i, cell->j, cell->k};
                    struct ImmersedSurfacePatch  patch = {nearest[p], {0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}};
                    Cmpnts                       polygon[12];
                    PetscReal                    patch_area = 0.0;
                    int                          corners = 3;

                    for (int c = 0; c < 3; ++c) polygon[c] = pieces[p].corner[c];
                    /* A piece reaches a domain face only from the two cells next to it. */
                    for (int axis = 0; axis < 3; ++axis) {
                        for (int side = 0; side < 2; ++side) {
                            const PetscInt domain_face = side ? extent[axis] - 2 : 0;
                            PetscInt       face[3] = {cell_index[0], cell_index[1], cell_index[2]};
                            Cmpnts         inward, zero = {0.0, 0.0, 0.0};
                            if (side ? cell_index[axis] < domain_face - 1 : cell_index[axis] > 2) continue;
                            face[axis] = domain_face;
                            inward = AddScaled(zero, side ? -1.0 : 1.0, metric[axis][face[2]][face[1]][face[0]]);
                            ClipPolygon(polygon, &corners, face_centre[axis][face[2]][face[1]][face[0]], inward);
                        }
                    }
                    for (int c = 1; c + 1 < corners; ++c) {
                        const Cmpnts    to_first = Difference(polygon[c], polygon[0]), to_second = Difference(polygon[c + 1], polygon[0]);
                        const Cmpnts    twice_area = CrossProduct(to_first, to_second);
                        const PetscReal part_area = 0.5 * PetscSqrtReal(DotProduct(twice_area, twice_area));
                        const Cmpnts    part_centre = AddScaled(polygon[0], 1.0 / 3.0, AddScaled(to_first, 1.0, to_second));
                        patch.area_vector = AddScaled(patch.area_vector, body->fluid_side == FLUID_INSIDE ? -0.5 : 0.5, twice_area);
                        patch.centre = AddScaled(patch.centre, part_area, part_centre);
                        patch_area += part_area;
                    }
                    if (patch_area <= 0.0) continue;
                    {
                        const Cmpnts weighted_centre = patch.centre, zero = {0.0, 0.0, 0.0};
                        patch.centre = AddScaled(zero, 1.0 / patch_area, weighted_centre);
                    }
                    if (patch_count == capacity) {
                        capacity = 2 * capacity + 64;
                        PetscCall(PetscRealloc(capacity * sizeof(*user->immersed_surface_patches), &user->immersed_surface_patches));
                    }
                    user->immersed_surface_patches[patch_count++] = patch;
                    area += patch_area;
                }
            }
            PetscCall(PetscFree6(nearest, distance_squared, least_distance, cell_size, grid_number, least_number));
            PetscCall(PetscFree(pieces));
            pieces = next_pieces;
            piece_count = next_count;
        }
        PetscCall(PetscFree(pieces));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &area, 1, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
        body->wetted_area += area;
        LOG_ALLOW(LOCAL, LOG_DEBUG, "Rank %d: %" PetscInt_FMT " pieces of immersed body '%s', whose wetted area is %.6e.\n",
                  simCtx->rank, patch_count - first_patch, body->name, (double)area);
    }
    user->immersed_surface_patch_count = patch_count;

    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lAj, (void *)&inverse_volume));
    for (int axis = 0; axis < 3; ++axis) {
        PetscCall(DMDAVecRestoreArrayRead(user->fda, face_centre_vectors[axis], (void *)&face_centre[axis]));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    }
    PetscCall(PetscFree2(coordinates, cell_order));
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/** @brief The sums ComputeImmersedBodyForces() keeps for each body. */
enum { FACE_PRESSURE, FACE_VISCOUS, FACE_TORQUE, FACE_MOMENTUM, SURFACE_PRESSURE, SURFACE_FRICTION, SURFACE_TORQUE, FORCE_SUM_COUNT };

/** @brief Add the pressure, viscous stress and momentum through the faces between fluid and boundary cells to each body's sums. */
static PetscErrorCode SumForcesOverFaces(UserCtx *user, Cmpnts *sums)
{
    const PetscReal    viscosity = 1.0 / user->simCtx->ren;
    const PetscInt     extent[3] = {user->info.mx, user->info.my, user->info.mz};
    const Vec          metric_vectors[3] = {user->lCsi, user->lEta, user->lZet};
    const Vec          gradient_metric_vectors[3] = {user->lICsi, user->lJEta, user->lKZet}; /* These belong to the inverse volumes. */
    const Vec          inverse_volume_vectors[3] = {user->lIAj, user->lJAj, user->lKAj};
    const Vec          face_centre_vectors[3] = {user->lCentx, user->lCenty, user->lCentz};
    const Cmpnts    ***metric[3] = {NULL, NULL, NULL}, ***face_centre[3] = {NULL, NULL, NULL}, ***ucat = NULL, ***ucont = NULL;
    const Cmpnts    ***gradient_metric[3] = {NULL, NULL, NULL};
    const PetscReal ***inverse_volume[3] = {NULL, NULL, NULL}, ***pressure = NULL, ***cell_type = NULL;
    const Cmpnts       zero = {0.0, 0.0, 0.0};
    PetscBool          periodic[3];

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    for (int axis = 0; axis < 3; ++axis) {
        PetscCall(DMDAVecGetArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
        PetscCall(DMDAVecGetArrayRead(user->fda, face_centre_vectors[axis], (void *)&face_centre[axis]));
        PetscCall(DMDAVecGetArrayRead(user->fda, gradient_metric_vectors[axis], (void *)&gradient_metric[axis]));
        PetscCall(DMDAVecGetArrayRead(user->da, inverse_volume_vectors[axis], (void *)&inverse_volume[axis]));
    }
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, (void *)&ucat));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcont, (void *)&ucont));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lP, (void *)&pressure));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const PetscInt                     here[3] = {cell->i, cell->j, cell->k};
        const Cmpnts                       cell_velocity = ucat[cell->k][cell->j][cell->i];
        Cmpnts                            *sum = &sums[FORCE_SUM_COUNT * cell->body];
        Cmpnts                             gradient[3] = {zero, zero, zero}; /* Of the x, y and z velocity. */

        /* Along each axis the difference is central, or one-sided where the other neighbour is solid or
           outside the domain, whose velocity is not the fluid's. */
        for (int axis = 0; axis < 3; ++axis) {
            const int step[3] = {axis == 0, axis == 1, axis == 2};
            Cmpnts    change = zero, scaled_metric = zero;
            int       sides = 0;

            for (int side = 0; side < 2; ++side) {
                const PetscInt offset = side ? 1 : -1, face_offset = side - 1;
                const PetscInt i = here[0] + offset * step[0], j = here[1] + offset * step[1], k = here[2] + offset * step[2];
                const PetscInt face_i = here[0] + face_offset * step[0], face_j = here[1] + face_offset * step[1], face_k = here[2] + face_offset * step[2];

                if (!periodic[axis] && (here[axis] + offset == 0 || here[axis] + offset == extent[axis] - 1)) continue;
                if (CellIsSolid(cell_type[k][j][i])) continue;
                change = AddScaled(change, offset, Difference(ucat[k][j][i], cell_velocity));
                scaled_metric = AddScaled(scaled_metric, inverse_volume[axis][face_k][face_j][face_i], gradient_metric[axis][face_k][face_j][face_i]);
                sides++;
            }
            if (sides == 0) continue;
            for (int component = 0; component < 3; ++component)
                gradient[component] = AddScaled(gradient[component], Component(change, component) / (sides * sides), scaled_metric);
        }

        for (int axis = 0; axis < 3; ++axis) {
            const int step[3] = {axis == 0, axis == 1, axis == 2};

            for (int side = 0; side < 2; ++side) {
                const PetscInt offset = side ? 1 : -1, face_offset = side - 1;
                const PetscInt i = here[0] + offset * step[0], j = here[1] + offset * step[1], k = here[2] + offset * step[2];
                const PetscInt face_i = here[0] + face_offset * step[0], face_j = here[1] + face_offset * step[1], face_k = here[2] + face_offset * step[2];
                Cmpnts         area_vector, pressure_force, viscous_force;

                if (!periodic[axis] && (here[axis] + offset == 0 || here[axis] + offset == extent[axis] - 1)) continue;
                if (!CellIsFluid(cell_type[k][j][i])) continue;
                area_vector = AddScaled(zero, offset, metric[axis][face_k][face_j][face_i]); /* Into the fluid. */
                pressure_force = AddScaled(zero, -pressure[k][j][i], area_vector);
                viscous_force.x = viscosity * (DotProduct(gradient[0], area_vector) + gradient[0].x * area_vector.x + gradient[1].x * area_vector.y + gradient[2].x * area_vector.z);
                viscous_force.y = viscosity * (DotProduct(gradient[1], area_vector) + gradient[0].y * area_vector.x + gradient[1].y * area_vector.y + gradient[2].y * area_vector.z);
                viscous_force.z = viscosity * (DotProduct(gradient[2], area_vector) + gradient[0].z * area_vector.x + gradient[1].z * area_vector.y + gradient[2].z * area_vector.z);
                sum[FACE_PRESSURE] = AddScaled(sum[FACE_PRESSURE], 1.0, pressure_force);
                sum[FACE_VISCOUS] = AddScaled(sum[FACE_VISCOUS], 1.0, viscous_force);
                sum[FACE_TORQUE] = AddScaled(sum[FACE_TORQUE], 1.0,
                                             CrossProduct(face_centre[axis][face_k][face_j][face_i], AddScaled(pressure_force, 1.0, viscous_force)));
                sum[FACE_MOMENTUM] = AddScaled(sum[FACE_MOMENTUM], -0.5 * offset * Component(ucont[face_k][face_j][face_i], axis),
                                               AddScaled(cell_velocity, 1.0, ucat[k][j][i]));
            }
        }
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lP, (void *)&pressure));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcont, (void *)&ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, (void *)&ucat));
    for (int axis = 0; axis < 3; ++axis) {
        PetscCall(DMDAVecRestoreArrayRead(user->da, inverse_volume_vectors[axis], (void *)&inverse_volume[axis]));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, gradient_metric_vectors[axis], (void *)&gradient_metric[axis]));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, face_centre_vectors[axis], (void *)&face_centre[axis]));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, metric_vectors[axis], (void *)&metric[axis]));
    }
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/** @brief Add the pressure and friction on the pieces of the wetted surface to each body's sums. */
static PetscErrorCode SumForcesOverSurface(UserCtx *user, Cmpnts *sums)
{
    const PetscReal    viscosity = 1.0 / user->simCtx->ren;
    const PetscReal ***pressure = NULL;
    const Cmpnts    ***ucat = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->da, user->P, (void *)&pressure));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (void *)&ucat));
    for (PetscInt n = 0; n < user->immersed_surface_patch_count; ++n) {
        const struct ImmersedSurfacePatch *patch = &user->immersed_surface_patches[n];
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[patch->cell];
        const Cmpnts    zero = {0.0, 0.0, 0.0};
        const PetscReal area = PetscSqrtReal(DotProduct(patch->area_vector, patch->area_vector));
        const Cmpnts    normal = AddScaled(zero, 1.0 / area, patch->area_vector);
        const Cmpnts    velocity_change = Difference(ucat[cell->k][cell->j][cell->i], cell->surface_velocity);
        Cmpnts          shear = AddScaled(cell->surface_shear, 1.0 / cell->wall_distance, velocity_change);
        Cmpnts          pressure_force, friction_force, *sum = &sums[FORCE_SUM_COUNT * cell->body];

        shear = AddScaled(shear, -DotProduct(shear, normal), normal);
        pressure_force = AddScaled(zero, -pressure[cell->k][cell->j][cell->i], patch->area_vector);
        friction_force = AddScaled(zero, viscosity * area, shear);
        sum[SURFACE_PRESSURE] = AddScaled(sum[SURFACE_PRESSURE], 1.0, pressure_force);
        sum[SURFACE_FRICTION] = AddScaled(sum[SURFACE_FRICTION], 1.0, friction_force);
        sum[SURFACE_TORQUE] = AddScaled(sum[SURFACE_TORQUE], 1.0, CrossProduct(patch->centre, AddScaled(pressure_force, 1.0, friction_force)));
    }
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (void *)&ucat));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->P, (void *)&pressure));
    PROFILE_HELPER_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref ComputeImmersedBodyForces().
 * @see ComputeImmersedBodyForces()
 */
PetscErrorCode ComputeImmersedBodyForces(UserCtx *user)
{
    SimCtx     *simCtx = user->simCtx;
    PetscMPIInt sum_count;
    Cmpnts     *sums = NULL;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(PetscMPIIntCast(3 * FORCE_SUM_COUNT * simCtx->immersedBodyCount, &sum_count));
    PetscCall(PetscCalloc1(FORCE_SUM_COUNT * simCtx->immersedBodyCount, &sums));
    PetscCall(SumForcesOverFaces(user, sums));
    PetscCall(SumForcesOverSurface(user, sums));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, sums, sum_count, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        struct ImmersedBody *body = &simCtx->immersedBodies[n];
        const Cmpnts        *sum = &sums[FORCE_SUM_COUNT * n];

        body->pressure_force = sum[FACE_PRESSURE];
        body->viscous_force = sum[FACE_VISCOUS];
        body->torque = sum[FACE_TORQUE];
        body->momentum_inflow = sum[FACE_MOMENTUM];
        body->surface_pressure_force = sum[SURFACE_PRESSURE];
        body->surface_friction_force = sum[SURFACE_FRICTION];
        body->surface_torque = sum[SURFACE_TORQUE];
    }
    PetscCall(PetscFree(sums));
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

/**
 * @brief Implementation of \ref LogImmersedBodyDiagnostics().
 * @see LogImmersedBodyDiagnostics()
 */
PetscErrorCode LogImmersedBodyDiagnostics(UserCtx *user)
{
    SimCtx *simCtx = user->simCtx;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    if (simCtx->immersedBodyCount > 0) PetscCall(ComputeImmersedBodyForces(user));
    if (simCtx->immersedBodyCount > 0 && simCtx->rank == 0) {
        const PetscReal L_ref = simCtx->scaling.L_ref, U_ref = simCtx->scaling.U_ref;
        const PetscReal force_scale = simCtx->scaling.P_ref * L_ref * L_ref, torque_scale = force_scale * L_ref;
        PetscReal       physical_time = 0.0;
        FILE           *file = NULL;

        PetscCall(PicurvPhysicalTime(simCtx, simCtx->ti, &physical_time));
        PetscCall(PicurvOpenDiagnosticsCsv(simCtx, simCtx->analysis_dir, "immersed_bodies.csv",
                                           "step,physical_time,body,area,net_flow_removed,correction_speed,"
                                           "pressure_force_x,pressure_force_y,pressure_force_z,"
                                           "viscous_force_x,viscous_force_y,viscous_force_z,torque_x,torque_y,torque_z,"
                                           "momentum_inflow_x,momentum_inflow_y,momentum_inflow_z,wetted_area,"
                                           "surface_pressure_force_x,surface_pressure_force_y,surface_pressure_force_z,"
                                           "surface_friction_force_x,surface_friction_force_y,surface_friction_force_z,"
                                           "surface_torque_x,surface_torque_y,surface_torque_z", &file));
        for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
            const struct ImmersedBody *body = &simCtx->immersedBodies[n];
            const Cmpnts    vectors[7] = {body->pressure_force, body->viscous_force, body->torque, body->momentum_inflow,
                                          body->surface_pressure_force, body->surface_friction_force, body->surface_torque};
            const PetscReal scales[7] = {force_scale, force_scale, torque_scale, force_scale, force_scale, force_scale, torque_scale};

            fprintf(file, "%d,%.10e,%s,%.10e,%.10e,%.10e", (int)simCtx->step, (double)physical_time, body->name,
                    (double)(body->flux_area * L_ref * L_ref), (double)(body->net_flux * U_ref * L_ref * L_ref),
                    (double)(body->flux_area > 0.0 ? body->net_flux * U_ref / body->flux_area : 0.0));
            for (int entry = 0; entry < 7; ++entry) {
                if (entry == 4) fprintf(file, ",%.10e", (double)(body->wetted_area * L_ref * L_ref));
                fprintf(file, ",%.10e,%.10e,%.10e", (double)(vectors[entry].x * scales[entry]), (double)(vectors[entry].y * scales[entry]),
                        (double)(vectors[entry].z * scales[entry]));
            }
            fprintf(file, "\n");
        }
        PetscCheck(fclose(file) == 0, PETSC_COMM_SELF, PETSC_ERR_FILE_WRITE, "Unable to close the immersed-body diagnostics file.");
    }
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

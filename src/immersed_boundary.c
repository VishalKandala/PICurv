#include "immersed_boundary.h"
#include "Boundaries.h"
#include "logging.h"
#include "setup.h"

/** @brief Triangles a leaf of the search tree holds at most. */
#define IMMERSED_SURFACE_LEAF_TRIANGLES 4
/** @brief A location this close to a surface, as a fraction of the surface's size, is on it. */
#define IMMERSED_SURFACE_CONTACT 1.0e-10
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
    const PetscInt nv = surface->num_vertices, nt = surface->num_triangles;
    PetscInt      *start = NULL, *fill = NULL, *edges = NULL;

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    PetscCall(PetscMalloc1(nt, &surface->triangle_normals));
    PetscCall(PetscMalloc1(nt, &surface->edge_normals));
    PetscCall(PetscCalloc1(nv, &surface->vertex_normals));
    PetscCall(PetscCalloc1(nv + 1, &start));
    for (PetscInt t = 0; t < nt; ++t) {
        const PetscInt *v = surface->triangles[t];
        const Cmpnts    p[3] = {surface->vertices[v[0]], surface->vertices[v[1]], surface->vertices[v[2]]};
        const Cmpnts    area = CrossProduct(Difference(p[1], p[0]), Difference(p[2], p[0]));
        const PetscReal size = PetscSqrtReal(DotProduct(area, area));
        const Cmpnts    zero = {0.0, 0.0, 0.0};

        PetscCheck(size > 0.0, PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE,
                   "Triangle %" PetscInt_FMT " of the surface has no area.", t);
        surface->triangle_normals[t] = AddScaled(zero, 1.0 / size, area);
        for (PetscInt c = 0; c < 3; ++c) {
            const Cmpnts    a = Difference(p[(c + 1) % 3], p[c]), b = Difference(p[(c + 2) % 3], p[c]);
            const Cmpnts    axb = CrossProduct(a, b);
            const PetscReal angle = PetscAtan2Real(PetscSqrtReal(DotProduct(axb, axb)), DotProduct(a, b));
            surface->vertex_normals[v[c]] = AddScaled(surface->vertex_normals[v[c]], angle, surface->triangle_normals[t]);
            start[PetscMin(v[c], v[(c + 1) % 3]) + 1]++;
        }
    }
    for (PetscInt n = 0; n < nv; ++n) start[n + 1] += start[n];
    PetscCall(PetscMalloc2(nv, &fill, 3 * nt, &edges));
    PetscCall(PetscArraycpy(fill, start, nv));
    for (PetscInt e = 0; e < 3 * nt; ++e) {
        const PetscInt *v = surface->triangles[e / 3];
        edges[fill[PetscMin(v[e % 3], v[(e % 3 + 1) % 3])]++] = e;
    }
    for (PetscInt e = 0; e < 3 * nt; ++e) {
        const PetscInt *v = surface->triangles[e / 3];
        const PetscInt  from = v[e % 3], to = v[(e % 3 + 1) % 3], low = PetscMin(from, to);
        PetscInt        shared = 0, partner = -1;

        for (PetscInt n = start[low]; n < start[low + 1]; ++n) {
            const PetscInt  other = edges[n];
            const PetscInt *w = surface->triangles[other / 3];
            const PetscInt  other_from = w[other % 3], other_to = w[(other % 3 + 1) % 3];
            if (other == e) continue;
            if (other_from == to && other_to == from) { shared++; partner = other / 3; }
            else if (other_from == from && other_to == to) shared += 2;
        }
        PetscCheck(shared == 1, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONG,
                   "The surface is not closed and consistently wound: the edge of triangle %" PetscInt_FMT
                   " between vertices %" PetscInt_FMT " and %" PetscInt_FMT " has no single opposite edge.",
                   e / 3, from, to);
        surface->edge_normals[e / 3][e % 3] = AddScaled(surface->triangle_normals[e / 3], 1.0, surface->triangle_normals[partner]);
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
static inline PetscReal NodeDistanceSquared(const ImmersedSurfaceNode *node, Cmpnts p)
{
    const PetscReal dx = PetscMax(PetscMax(node->min_coords.x - p.x, p.x - node->max_coords.x), 0.0);
    const PetscReal dy = PetscMax(PetscMax(node->min_coords.y - p.y, p.y - node->max_coords.y), 0.0);
    const PetscReal dz = PetscMax(PetscMax(node->min_coords.z - p.z, p.z - node->max_coords.z), 0.0);
    return dx * dx + dy * dy + dz * dz;
}

/**
 * @brief The point of one triangle nearest a location, and the pseudonormal of the vertex, edge
 *        or interior that holds it.
 * @details Finds the region of the triangle's plane the location projects into (Ericson,
 *          Real-Time Collision Detection, section 5.1.5).
 */
static inline Cmpnts NearestPointOfTriangle(const ImmersedSurface *surface, PetscInt t, Cmpnts p, Cmpnts *pseudonormal)
{
    const PetscInt *v = surface->triangles[t];
    const Cmpnts    a = surface->vertices[v[0]], b = surface->vertices[v[1]], c = surface->vertices[v[2]];
    const Cmpnts    ab = Difference(b, a), ac = Difference(c, a);
    const Cmpnts    ap = Difference(p, a), bp = Difference(p, b), cp = Difference(p, c);
    const PetscReal d1 = DotProduct(ab, ap), d2 = DotProduct(ac, ap);
    const PetscReal d3 = DotProduct(ab, bp), d4 = DotProduct(ac, bp);
    const PetscReal d5 = DotProduct(ab, cp), d6 = DotProduct(ac, cp);
    const PetscReal va = d3 * d6 - d5 * d4, vb = d5 * d2 - d1 * d6, vc = d1 * d4 - d3 * d2;

    if (d1 <= 0.0 && d2 <= 0.0) { *pseudonormal = surface->vertex_normals[v[0]]; return a; }
    if (d3 >= 0.0 && d4 <= d3)  { *pseudonormal = surface->vertex_normals[v[1]]; return b; }
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0) { *pseudonormal = surface->edge_normals[t][0]; return AddScaled(a, d1 / (d1 - d3), ab); }
    if (d6 >= 0.0 && d5 <= d6)  { *pseudonormal = surface->vertex_normals[v[2]]; return c; }
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0) { *pseudonormal = surface->edge_normals[t][2]; return AddScaled(a, d2 / (d2 - d6), ac); }
    if (va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0) {
        *pseudonormal = surface->edge_normals[t][1];
        return AddScaled(b, (d4 - d3) / ((d4 - d3) + (d5 - d6)), Difference(c, b));
    }
    *pseudonormal = surface->triangle_normals[t];
    return AddScaled(AddScaled(a, vb / (va + vb + vc), ab), vc / (va + vb + vc), ac);
}

/**
 * @brief Implementation of \ref ImmersedSurfaceFindNearestPoint().
 * @see ImmersedSurfaceFindNearestPoint()
 */
PetscErrorCode ImmersedSurfaceFindNearestPoint(const ImmersedSurface *surface, Cmpnts location,
                                               Cmpnts *nearest, PetscReal *distance)
{
    PetscInt  pending[IMMERSED_SURFACE_MAX_DEPTH], num_pending = 1, best = -1;
    PetscReal best_squared = PETSC_MAX_REAL;
    Cmpnts    best_normal = {0.0, 0.0, 0.0};

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    pending[0] = 0;
    while (num_pending > 0) {
        const PetscInt             n = pending[--num_pending];
        const ImmersedSurfaceNode *node = &surface->nodes[n];

        if (NodeDistanceSquared(node, location) > best_squared) continue;
        if (node->count == 0) {
            const PetscInt child[2] = {n + 1, node->second_child};
            const int      nearer = NodeDistanceSquared(&surface->nodes[child[1]], location) <
                                    NodeDistanceSquared(&surface->nodes[child[0]], location);
            PetscCheck(num_pending + 2 <= IMMERSED_SURFACE_MAX_DEPTH, PETSC_COMM_SELF, PETSC_ERR_PLIB,
                       "The surface search tree is deeper than its stack.");
            pending[num_pending++] = child[1 - nearer];
            pending[num_pending++] = child[nearer];
            continue;
        }
        for (PetscInt m = node->first; m < node->first + node->count; ++m) {
            const PetscInt  t = surface->triangle_order[m];
            Cmpnts          normal;
            const Cmpnts    point = NearestPointOfTriangle(surface, t, location, &normal);
            const Cmpnts    away = Difference(location, point);
            const PetscReal squared = DotProduct(away, away);

            if (squared < best_squared || (squared == best_squared && t < best)) {
                best = t;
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
static PetscErrorCode FindNearestBody(const SimCtx *simCtx, Cmpnts location, PetscInt *body, Cmpnts *surface_point,
                                      PetscReal *distance)
{
    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    *distance = PETSC_MAX_REAL;
    for (PetscInt n = 0; n < simCtx->immersedBodyCount; ++n) {
        Cmpnts    point;
        PetscReal outward;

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
                PetscCall(FindNearestBody(simCtx, cent[k][j][i], &body, &point, &distance[k][j][i]));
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
static inline PetscInt FindGroupRoot(PetscInt *parent, PetscInt n)
{
    while (parent[n] != n) { parent[n] = parent[parent[n]]; n = parent[n]; }
    return n;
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
    const PetscInt      m[3] = {info.mx, info.my, info.mz};
    const PetscReal  ***cell_type = NULL, ***seen = NULL;
    PetscReal        ***number = NULL, *lowest = NULL;
    PetscInt            lo[3], hi[3], n[3], *parent = NULL, changed = 1;
    PetscBool           periodic[3];
    PetscReal           first[2];
    PetscInt64          cells[2] = {0, 0};
    Vec                 group, lgroup;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    GetOwnedInteriorCellBounds(&info, lo, hi);
    for (int a = 0; a < 3; ++a) n[a] = PetscMax(hi[a] - lo[a], 0);
    PetscCall(PetscMalloc2(n[0] * n[1] * n[2], &parent, n[0] * n[1] * n[2], &lowest));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
#define GROUP_ENTRY(i, j, k) ((((k) - lo[2]) * n[1] + ((j) - lo[1])) * n[0] + ((i) - lo[0]))
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const PetscInt entry = GROUP_ENTRY(i, j, k), below[3][3] = {{i - 1, j, k}, {i, j - 1, k}, {i, j, k - 1}};
                parent[entry] = entry;
                lowest[entry] = ((PetscReal)k * m[1] + j) * m[0] + i;
                if (!CellIsFluid(cell_type[k][j][i])) continue;
                for (int a = 0; a < 3; ++a) {
                    const PetscInt *c = below[a];
                    if (c[a] < lo[a] || !CellIsFluid(cell_type[c[2]][c[1]][c[0]])) continue;
                    const PetscInt r = FindGroupRoot(parent, GROUP_ENTRY(c[0], c[1], c[2])), s = FindGroupRoot(parent, entry);
                    parent[PetscMax(r, s)] = PetscMin(r, s);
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
                        const int a = side / 2;
                        PetscInt  c[3] = {i, j, k};
                        c[a] += (side % 2) ? 1 : -1;
                        /* Across a periodic seam the neighbour is the wrapped ghost of the cell at
                           the other end: index -2 is the last cell, m + 1 the first. */
                        if (periodic[a] && c[a] == 0) c[a] = -2;
                        else if (periodic[a] && c[a] == m[a] - 1) c[a] = m[a] + 1;
                        const PetscReal theirs = seen[c[2]][c[1]][c[0]];
                        if (theirs >= 0.0 && theirs < *mine) { *mine = theirs; changed = 1; }
                    }
                }
            }
        }
        PetscCall(DMDAVecRestoreArrayRead(user->da, lgroup, (void *)&seen));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &changed, 1, MPIU_INT, MPI_MAX, PETSC_COMM_WORLD));
    }

    /* The two lowest group numbers, and how many cells the first group and all others hold. */
    for (int g = 0; g < 2; ++g) {
        first[g] = PETSC_MAX_REAL;
        for (PetscInt k = lo[2]; k < hi[2]; ++k) {
            for (PetscInt j = lo[1]; j < hi[1]; ++j) {
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    if (!CellIsFluid(cell_type[k][j][i])) continue;
                    const PetscReal value = lowest[FindGroupRoot(parent, GROUP_ENTRY(i, j, k))];
                    if (g == 1) cells[value == first[0] ? 0 : 1]++;
                    if (g == 0 || value != first[0]) first[g] = PetscMin(first[g], value);
                }
            }
        }
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &first[g], 1, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD));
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
                (int)(at % m[0]), (int)(at / m[0] % m[1]), (int)(at / m[0] / m[1]));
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
    const Cmpnts    e1 = Difference(corner[1], corner[0]), e2 = Difference(corner[2], corner[0]);
    const Cmpnts    h = CrossProduct(direction, e2), s = Difference(origin, corner[0]), q = CrossProduct(s, e1);
    const PetscReal det = DotProduct(e1, h);
    /* A crossing on an edge shared by two triangles must not be missed by both, nor one along a
       domain face by the round-off in the normal of a cell very near the wall. */
    const PetscReal slack = 1.0e-6;

    if (det == 0.0) return PETSC_FALSE;
    weight[1] = DotProduct(s, h) / det;
    weight[2] = DotProduct(direction, q) / det;
    weight[0] = 1.0 - weight[1] - weight[2];
    if (weight[0] < -slack || weight[1] < -slack || weight[2] < -slack) return PETSC_FALSE;
    return (PetscBool)(DotProduct(e2, q) / det > 0.0);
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
    const PetscInt        m[3] = {user->info.mx, user->info.my, user->info.mz}, at[3] = {cell->i, cell->j, cell->k};
    const Cmpnts          centre = cent[cell->k][cell->j][cell->i];
    const PetscReal       negligible = 1.0e-6; /* A weight this small does not count as using the corner. */
    PetscInt              best_score = PETSC_MAX_INT;
    PetscInt              donor[3][3] = {{0}};
    PetscReal             weight[3] = {0.0, 0.0, 0.0};
    PetscBool             periodic[3], usable[3][3];

    PetscFunctionBeginUser;
    PROFILE_HELPER_BEGIN;
    GetPeriodicAxes(user->simCtx, periodic);
    /* The dummy cells of a non-periodic axis have no centre, so nothing beyond a domain face is a donor. */
    for (int a = 0; a < 3; ++a)
        for (PetscInt d = -1; d <= 1; ++d)
            usable[a][d + 1] = (PetscBool)(periodic[a] || (at[a] + d >= 1 && at[a] + d <= m[a] - 2));

    for (int side = 0; side < 6; ++side) {
        const int      a = side / 2, b = (a + 1) % 3, c = (a + 2) % 3;
        const PetscInt da = (side % 2) ? 1 : -1;
        if (!usable[a][da + 1]) continue;
        for (PetscInt db = -1; db <= 0; ++db) {
            for (PetscInt dc = -1; dc <= 0; ++dc) {
                const PetscInt around[4][2] = {{db, dc}, {db + 1, dc}, {db + 1, dc + 1}, {db, dc + 1}};
                PetscInt       corner[4][3];
                if (!usable[b][db + 1] || !usable[b][db + 2] || !usable[c][dc + 1] || !usable[c][dc + 2]) continue;
                for (int q = 0; q < 4; ++q) {
                    corner[q][a] = at[a] + da;
                    corner[q][b] = at[b] + around[q][0];
                    corner[q][c] = at[c] + around[q][1];
                }
                for (int cut = 0; cut < 4; ++cut) {
                    Cmpnts    point[3];
                    PetscReal trial[3];
                    PetscInt  score = 0;
                    for (int d = 0; d < 3; ++d) {
                        const PetscInt *n = corner[cuts[cut][d]];
                        point[d] = cent[n[2]][n[1]][n[0]];
                    }
                    if (!RayCrossesTriangle(centre, cell->normal, point, trial)) continue;
                    for (int d = 0; d < 3; ++d) {
                        const PetscInt *n = corner[cuts[cut][d]];
                        if (trial[d] <= negligible) continue;
                        if (CellIsSolid(cell_type[n[2]][n[1]][n[0]])) score += 4;
                        else if (CellIsImmersedBoundary(cell_type[n[2]][n[1]][n[0]])) score += 1;
                    }
                    if (score >= best_score) continue;
                    best_score = score;
                    for (int d = 0; d < 3; ++d) {
                        weight[d] = PetscMax(trial[d], 0.0);
                        for (int e = 0; e < 3; ++e) donor[d][e] = corner[cuts[cut][d]][e];
                    }
                }
            }
        }
    }

    {
        PetscReal total = 0.0;
        Cmpnts    mean = {0.0, 0.0, 0.0};
        cell->num_donors = 0;
        for (int d = 0; best_score < PETSC_MAX_INT && d < 3; ++d) {
            const PetscInt *n = donor[d];
            if (CellIsSolid(cell_type[n[2]][n[1]][n[0]]) && weight[d] > negligible) continue;
            for (int e = 0; e < 3; ++e) cell->donor_cells[cell->num_donors][e] = n[e];
            cell->donor_weights[cell->num_donors++] = weight[d];
            total += weight[d];
        }
        if (total <= 3.0 * negligible) cell->num_donors = 0;
        for (PetscInt d = 0; d < cell->num_donors; ++d) {
            const PetscInt *n = cell->donor_cells[d];
            cell->donor_weights[d] /= total;
            mean = AddScaled(mean, cell->donor_weights[d], cent[n[2]][n[1]][n[0]]);
        }
        if (cell->num_donors > 0) cell->donor_distance = DotProduct(Difference(mean, cell->surface_point), cell->normal);
    }

    /* The normal leaves through a domain face or meets only solid cells: use the neighbour
       farthest from the bodies, at its own distance. */
    if (cell->num_donors == 0) {
        cell->donor_distance = 0.0;
        for (PetscInt dk = -1; dk <= 1; ++dk) {
            for (PetscInt dj = -1; dj <= 1; ++dj) {
                for (PetscInt di = -1; di <= 1; ++di) {
                    const PetscInt i = at[0] + di, j = at[1] + dj, k = at[2] + dk;
                    if ((!di && !dj && !dk) || !usable[0][di + 1] || !usable[1][dj + 1] || !usable[2][dk + 1]) continue;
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
    count = 0;
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                if (!CellIsImmersedBoundary(cell_type[k][j][i])) continue;
                struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[count++];
                const Cmpnts                 zero = {0.0, 0.0, 0.0};
                struct ImmersedBody         *body;

                cell->i = i; cell->j = j; cell->k = k;
                PetscCall(FindNearestBody(simCtx, cent[k][j][i], &cell->body, &cell->surface_point, &cell->wall_distance));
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
 * @brief Implementation of \ref ZeroImmersedBodyFluxes().
 * @see ZeroImmersedBodyFluxes()
 */
PetscErrorCode ZeroImmersedBodyFluxes(UserCtx *user, Vec ucont)
{
    const DMDALocalInfo info = user->info;
    const PetscReal  ***cell_type = NULL;
    Cmpnts           ***flux = NULL;

    PetscFunctionBeginUser;
    PROFILE_FUNCTION_BEGIN;
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecGetArray(user->fda, ucont, &flux));
    for (PetscInt k = info.zs; k < PetscMin(info.zs + info.zm, info.mz - 1); ++k) {
        for (PetscInt j = info.ys; j < PetscMin(info.ys + info.ym, info.my - 1); ++j) {
            for (PetscInt i = info.xs; i < PetscMin(info.xs + info.xm, info.mx - 1); ++i) {
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 0)) flux[k][j][i].x = 0.0;
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 1)) flux[k][j][i].y = 0.0;
                if (MomentumRowIsNonFluid(cell_type, i, j, k, 2)) flux[k][j][i].z = 0.0;
            }
        }
    }
    PetscCall(DMDAVecRestoreArray(user->fda, ucont, &flux));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    LOG_ALLOW(GLOBAL, LOG_DEBUG, "Block %" PetscInt_FMT ": fluxes zeroed on the faces of cells that are not fluid.\n", user->_this);
    PROFILE_FUNCTION_END;
    PetscFunctionReturn(0);
}

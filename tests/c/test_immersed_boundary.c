/**
 * @file test_immersed_boundary.c
 * @brief C unit tests of the immersed-body setup: surface distance, cell types on every level,
 *        fluid connectivity and the donors of the cells next to a body.
 */

#include "test_support.h"

#include "Boundaries.h"
#include "immersed_boundary.h"
#include "initialcondition.h"
#include "io.h"
#include "momentumsolvers.h"
#include "setup.h"
#include "solvers.h"

#define PERIODIC_SPAN_BCS                          \
    "-Xi WALL noslip\n+Xi WALL noslip\n"           \
    "-Eta WALL noslip\n+Eta WALL noslip\n"         \
    "-Zeta PERIODIC geometric\n+Zeta PERIODIC geometric\n"

/** @brief Make a point from its coordinates. */
static Cmpnts Point(PetscReal x, PetscReal y, PetscReal z)
{
    const Cmpnts p = {x, y, z};
    return p;
}

/**
 * @brief Allocate a surface and copy its vertices and triangles in; no search tree yet.
 */
static PetscErrorCode FillSurface(ImmersedSurface *surface, PetscInt nv, const Cmpnts *vertices, PetscInt nt,
                                  const PetscInt (*triangles)[3])
{
    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(surface, sizeof(*surface)));
    surface->num_vertices = nv;
    surface->num_triangles = nt;
    PetscCall(PetscMalloc1(nv, &surface->vertices));
    PetscCall(PetscMalloc1(nt, &surface->triangles));
    PetscCall(PetscMemcpy(surface->vertices, vertices, nv * sizeof(*vertices)));
    PetscCall(PetscMemcpy(surface->triangles, triangles, nt * sizeof(*triangles)));
    PetscFunctionReturn(0);
}

/** @brief The triangles of a box whose vertex n has its high x, y or z where bit 0, 1 or 2 of n is set. */
static const PetscInt kBoxTriangles[12][3] = {{0, 2, 1}, {1, 2, 3}, {4, 5, 6}, {5, 7, 6}, {0, 1, 4}, {1, 5, 4},
                                              {2, 6, 3}, {3, 6, 7}, {0, 4, 2}, {2, 4, 6}, {1, 3, 5}, {3, 7, 5}};

/** @brief A closed box surface between two corners. */
static PetscErrorCode BoxSurface(ImmersedSurface *surface, Cmpnts low, Cmpnts high)
{
    Cmpnts vertices[8];

    PetscFunctionBeginUser;
    for (int n = 0; n < 8; ++n)
        vertices[n] = Point((n & 1) ? high.x : low.x, (n & 2) ? high.y : low.y, (n & 4) ? high.z : low.z);
    PetscCall(FillSurface(surface, 8, vertices, 12, kBoxTriangles));
    PetscFunctionReturn(0);
}

/** @brief A closed surface of revolution about z: rings of `around` points at the given radii and heights, with a point at each end. */
static PetscErrorCode RevolvedSurface(ImmersedSurface *surface, Cmpnts centre, PetscInt rings, const PetscReal *radius,
                                      const PetscReal *height, PetscReal low, PetscReal high, PetscInt around)
{
    const PetscInt nv = rings * around + 2, nt = 2 * rings * around;
    Cmpnts        *vertices;
    PetscInt     (*triangles)[3], t = 0;

    PetscFunctionBeginUser;
    PetscCall(PetscMalloc1(nv, &vertices));
    PetscCall(PetscMalloc1(nt, &triangles));
    for (PetscInt r = 0; r < rings; ++r)
        for (PetscInt a = 0; a < around; ++a) {
            const PetscReal angle = 2.0 * PETSC_PI * a / around;
            vertices[r * around + a] = Point(centre.x + radius[r] * PetscCosReal(angle), centre.y + radius[r] * PetscSinReal(angle),
                                             centre.z + height[r]);
        }
    vertices[nv - 2] = Point(centre.x, centre.y, centre.z + low);
    vertices[nv - 1] = Point(centre.x, centre.y, centre.z + high);
    for (PetscInt a = 0; a < around; ++a) {
        const PetscInt b = (a + 1) % around, top = (rings - 1) * around;
        triangles[t][0] = nv - 2; triangles[t][1] = b; triangles[t++][2] = a;
        triangles[t][0] = nv - 1; triangles[t][1] = top + a; triangles[t++][2] = top + b;
        for (PetscInt r = 0; r + 1 < rings; ++r) {
            const PetscInt p = r * around + a, q = r * around + b;
            triangles[t][0] = p; triangles[t][1] = q; triangles[t++][2] = q + around;
            triangles[t][0] = p; triangles[t][1] = q + around; triangles[t++][2] = p + around;
        }
    }
    PetscCall(FillSurface(surface, nv, vertices, nt, (const PetscInt(*)[3])triangles));
    PetscCall(PetscFree(vertices));
    PetscCall(PetscFree(triangles));
    PetscFunctionReturn(0);
}

/** @brief A closed sphere surface, fine enough to lie within 0.2 percent of the radius. */
static PetscErrorCode SphereSurface(ImmersedSurface *surface, Cmpnts centre, PetscReal radius)
{
    enum { RINGS = 63 };
    PetscReal ring_radius[RINGS], ring_height[RINGS];

    PetscFunctionBeginUser;
    for (PetscInt r = 0; r < RINGS; ++r) {
        const PetscReal polar = PETSC_PI * (r + 1) / (RINGS + 1);
        ring_radius[r] = radius * PetscSinReal(polar);
        ring_height[r] = -radius * PetscCosReal(polar);
    }
    PetscCall(RevolvedSurface(surface, centre, RINGS, ring_radius, ring_height, -radius, radius, 96));
    PetscFunctionReturn(0);
}

/** @brief A closed cylinder surface along z. */
static PetscErrorCode CylinderSurface(ImmersedSurface *surface, Cmpnts centre, PetscReal radius, PetscReal low, PetscReal high)
{
    const PetscReal ring_radius[2] = {radius, radius}, ring_height[2] = {low, high};

    PetscFunctionBeginUser;
    PetscCall(RevolvedSurface(surface, centre, 2, ring_radius, ring_height, low, high, 128));
    PetscFunctionReturn(0);
}

/** @brief Write a surface as a PICSURF file on rank 0, then free it. */
static PetscErrorCode WriteSurface(ImmersedSurface *surface, const char *path)
{
    PetscMPIInt rank;

    PetscFunctionBeginUser;
    PetscCallMPI(MPI_Comm_rank(PETSC_COMM_WORLD, &rank));
    if (rank == 0) {
        FILE *fd = fopen(path, "w");
        PetscCheck(fd, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot write %s.", path);
        fprintf(fd, "PICSURF\n%d %d\n", (int)surface->num_vertices, (int)surface->num_triangles);
        for (PetscInt n = 0; n < surface->num_vertices; ++n)
            fprintf(fd, "%.17e %.17e %.17e\n", (double)surface->vertices[n].x, (double)surface->vertices[n].y, (double)surface->vertices[n].z);
        for (PetscInt n = 0; n < surface->num_triangles; ++n)
            fprintf(fd, "%d %d %d\n", (int)surface->triangles[n][0], (int)surface->triangles[n][1], (int)surface->triangles[n][2]);
        fclose(fd);
    }
    PetscCallMPI(MPI_Barrier(PETSC_COMM_WORLD));
    PetscCall(ImmersedSurfaceDestroy(surface));
    PetscFunctionReturn(0);
}

/** @brief A run context with the given bodies, set up as the simulator does it. */
typedef struct BodyFixture {
    SimCtx *simCtx;
    UserCtx *user;
    char surfaces[PETSC_MAX_PATH_LEN], tmpdir[PETSC_MAX_PATH_LEN];
} BodyFixture;

/** @brief Write the surfaces (freeing them) and build a context on them; the bodies are not located on the grid yet. */
static PetscErrorCode BuildBodyFixture(BodyFixture *fixture, const char *bcs, const char *grid_options, PetscInt count,
                                       ImmersedSurface *surfaces, const char *const *sides)
{
    char   options[8 * PETSC_MAX_PATH_LEN], path[PETSC_MAX_PATH_LEN];
    size_t used;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(fixture, sizeof(*fixture)));
    PetscCall(PicurvMakeTempDir(fixture->surfaces, sizeof(fixture->surfaces)));
    PetscCall(PetscSNPrintf(options, sizeof(options), "%s-immersed_body_count %d\n", grid_options, (int)count));
    for (PetscInt n = 0; n < count; ++n) {
        PetscCall(PetscSNPrintf(path, sizeof(path), "%s/body_%d.picsurf", fixture->surfaces, (int)n));
        PetscCall(WriteSurface(&surfaces[n], path));
        PetscCall(PetscStrlen(options, &used));
        PetscCall(PetscSNPrintf(options + used, sizeof(options) - used,
                                "-immersed_body_%d_name body%d\n-immersed_body_%d_surface_file %s\n-immersed_body_%d_fluid_side %s\n",
                                (int)n, (int)n, (int)n, path, (int)n, sides[n]));
    }
    PetscCall(PicurvBuildTinyRuntimeContextWithOptions(bcs, PETSC_FALSE, options, &fixture->simCtx, &fixture->user,
                                                       fixture->tmpdir, sizeof(fixture->tmpdir)));
    PetscFunctionReturn(0);
}

/** @brief Free a body fixture and its files. */
static PetscErrorCode DestroyBodyFixture(BodyFixture *fixture)
{
    PetscFunctionBeginUser;
    PetscCall(PicurvDestroyRuntimeContext(&fixture->simCtx));
    PetscCall(PicurvRemoveTempDir(fixture->tmpdir));
    PetscCall(PicurvRemoveTempDir(fixture->surfaces));
    PetscCall(PetscOptionsClear(NULL));
    PetscFunctionReturn(0);
}

/** @brief Assert the nearest point and signed distance of one location. */
static PetscErrorCode AssertNearest(const ImmersedSurface *surface, Cmpnts location, Cmpnts nearest, PetscReal distance,
                                    const char *context)
{
    Cmpnts    point;
    PetscReal found;

    PetscFunctionBeginUser;
    PetscCall(ImmersedSurfaceFindNearestPoint(surface, location, &point, &found));
    PetscCall(PicurvAssertRealNear(distance, found, 1.0e-13, context));
    PetscCall(PicurvAssertRealNear(nearest.x, point.x, 1.0e-13, context));
    PetscCall(PicurvAssertRealNear(nearest.y, point.y, 1.0e-13, context));
    PetscCall(PicurvAssertRealNear(nearest.z, point.z, 1.0e-13, context));
    PetscFunctionReturn(0);
}

/**
 * @brief The nearest point of a box is exact when it lies in a face, on an edge and at a vertex,
 *        and the distance is negative inside.
 */
static PetscErrorCode TestNearestPointOfBox(void)
{
    ImmersedSurface box;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&box, Point(0.0, 0.0, 0.0), Point(1.0, 2.0, 3.0)));
    PetscCall(ImmersedSurfaceBuildSearch(&box));
    PetscCall(AssertNearest(&box, Point(1.5, 0.7, 1.1), Point(1.0, 0.7, 1.1), 0.5, "nearest point in a face"));
    PetscCall(AssertNearest(&box, Point(0.4, 0.7, -2.0), Point(0.4, 0.7, 0.0), 2.0, "nearest point in the low face"));
    PetscCall(AssertNearest(&box, Point(1.3, 2.4, 1.1), Point(1.0, 2.0, 1.1), 0.5, "nearest point on an edge"));
    PetscCall(AssertNearest(&box, Point(-1.0, -2.0, -2.0), Point(0.0, 0.0, 0.0), 3.0, "nearest point at a vertex"));
    PetscCall(AssertNearest(&box, Point(0.9, 1.0, 1.4), Point(1.0, 1.0, 1.4), -0.1, "inside the box"));
    PetscCall(AssertNearest(&box, Point(1.0, 0.5, 0.5), Point(1.0, 0.5, 0.5), 0.0, "on the box"));
    PetscCall(ImmersedSurfaceDestroy(&box));
    PetscFunctionReturn(0);
}

/**
 * @brief The side is right around a reentrant edge, where the nearest triangle's own normal can
 *        point the wrong way: the notched prism is the square [0,2]^2 without [1,2]^2, along z.
 */
static PetscErrorCode TestSideNearReentrantEdge(void)
{
    static const PetscReal corner[6][2] = {{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}};
    static const PetscInt  cap[4][3] = {{0, 1, 2}, {0, 2, 3}, {0, 3, 4}, {0, 4, 5}};
    Cmpnts                 vertices[12];
    PetscInt               triangles[20][3], t = 0;
    ImmersedSurface        prism;

    PetscFunctionBeginUser;
    for (int n = 0; n < 6; ++n) {
        vertices[n] = Point(corner[n][0], corner[n][1], 0.0);
        vertices[n + 6] = Point(corner[n][0], corner[n][1], 1.0);
    }
    for (int n = 0; n < 4; ++n, t += 2) {
        triangles[t][0] = cap[n][0]; triangles[t][1] = cap[n][2]; triangles[t][2] = cap[n][1];
        for (int c = 0; c < 3; ++c) triangles[t + 1][c] = cap[n][c] + 6;
    }
    for (int n = 0; n < 6; ++n) {
        const PetscInt next = (n + 1) % 6;
        triangles[t][0] = n; triangles[t][1] = next; triangles[t++][2] = next + 6;
        triangles[t][0] = n; triangles[t][1] = next + 6; triangles[t++][2] = n + 6;
    }
    PetscCall(FillSurface(&prism, 12, vertices, 20, (const PetscInt(*)[3])triangles));
    PetscCall(ImmersedSurfaceBuildSearch(&prism));
    for (PetscInt j = 0; j < 40; ++j) {
        for (PetscInt i = 0; i < 40; ++i) {
            const PetscReal x = -0.3 + 0.0671 * i, y = -0.3 + 0.0673 * j;
            const PetscBool inside = (PetscBool)(x > 0.0 && y > 0.0 && ((x < 2.0 && y < 1.0) || (x < 1.0 && y < 2.0)));
            Cmpnts          point;
            PetscReal       distance;
            PetscCall(ImmersedSurfaceFindNearestPoint(&prism, Point(x, y, 0.45), &point, &distance));
            PetscCall(PicurvAssertBool((PetscBool)((distance < 0.0) == inside), "the side of the notched prism"));
        }
    }
    PetscCall(AssertNearest(&prism, Point(0.9, 0.9, 0.5), Point(1.0, 1.0, 0.5), -PetscSqrtReal(0.02), "inside, nearest the reentrant edge"));
    PetscCall(AssertNearest(&prism, Point(1.1, 1.3, 0.5), Point(1.0, 1.3, 0.5), 0.1, "in the notch"));
    PetscCall(ImmersedSurfaceDestroy(&prism));
    PetscFunctionReturn(0);
}

/**
 * @brief The side is right around an acute edge and an acute tip, where a location can lie behind
 *        one of the triangles that meet there and still be outside. Repeated with every corner of
 *        the triangles first, so each edge and vertex takes its turn.
 */
static PetscErrorCode TestSideNearAcuteEdgeAndTip(void)
{
    static const PetscInt wedge_triangles[8][3] = {{0, 2, 1}, {3, 4, 5}, {0, 1, 4}, {0, 4, 3}, {1, 2, 5}, {1, 5, 4}, {2, 0, 3}, {2, 3, 5}};
    static const PetscInt spike_triangles[6][3] = {{0, 2, 1}, {0, 3, 2}, {0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
    const Cmpnts          wedge_vertices[6] = {{0, 0, 0}, {1, -0.05, 0}, {1, 0.05, 0}, {0, 0, 1}, {1, -0.05, 1}, {1, 0.05, 1}};
    const Cmpnts          spike_vertices[5] = {{-0.05, -0.05, 0}, {0.05, -0.05, 0}, {0.05, 0.05, 0}, {-0.05, 0.05, 0}, {0, 0, 1}};
    ImmersedSurface       wedge, spike;

    PetscFunctionBeginUser;
    for (PetscInt first = 0; first < 3; ++first) {
        PetscInt wedge_turned[8][3], spike_turned[6][3];
        for (PetscInt c = 0; c < 3; ++c) {
            for (PetscInt t = 0; t < 8; ++t) wedge_turned[t][c] = wedge_triangles[t][(first + c) % 3];
            for (PetscInt t = 0; t < 6; ++t) spike_turned[t][c] = spike_triangles[t][(first + c) % 3];
        }
        PetscCall(FillSurface(&wedge, 6, wedge_vertices, 8, (const PetscInt(*)[3])wedge_turned));
        PetscCall(FillSurface(&spike, 5, spike_vertices, 6, (const PetscInt(*)[3])spike_turned));
        PetscCall(ImmersedSurfaceBuildSearch(&wedge));
        PetscCall(ImmersedSurfaceBuildSearch(&spike));
        for (int side = -1; side <= 1; side += 2) {
            const PetscReal edge = PetscSqrtReal(0.02 * 0.02 + 0.2 * 0.2);
            PetscCall(AssertNearest(&wedge, Point(-0.02, 0.2 * side, 0.4), Point(0, 0, 0.4), edge, "outside, beside the wedge's edge"));
            PetscCall(AssertNearest(&spike, Point(0.2 * side, 0.0, 1.02), Point(0, 0, 1), edge, "outside, beside the spike's tip along x"));
            PetscCall(AssertNearest(&spike, Point(0.0, 0.2 * side, 1.02), Point(0, 0, 1), edge, "outside, beside the spike's tip along y"));
        }
        PetscCall(ImmersedSurfaceDestroy(&wedge));
        PetscCall(ImmersedSurfaceDestroy(&spike));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief A surface with a missing triangle, or one wound the wrong way, has no side and is refused.
 */
static PetscErrorCode TestOpenOrMiswoundSurfaceIsRefused(void)
{
    ImmersedSurface open_box, flipped;
    PetscErrorCode  open_error, flipped_error;
    PetscInt        swap;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&open_box, Point(0, 0, 0), Point(1, 1, 1)));
    open_box.num_triangles = 11;
    PetscCall(BoxSurface(&flipped, Point(0, 0, 0), Point(1, 1, 1)));
    swap = flipped.triangles[4][0]; flipped.triangles[4][0] = flipped.triangles[4][1]; flipped.triangles[4][1] = swap;
    PetscCall(PetscPushErrorHandler(PetscReturnErrorHandler, NULL));
    open_error = ImmersedSurfaceBuildSearch(&open_box);
    flipped_error = ImmersedSurfaceBuildSearch(&flipped);
    PetscCall(PetscPopErrorHandler());
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_ARG_WRONG, (PetscInt)open_error, "an open surface must be refused"));
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_ARG_WRONG, (PetscInt)flipped_error, "a triangle wound the wrong way must be refused"));
    PetscCall(ImmersedSurfaceDestroy(&open_box));
    PetscCall(ImmersedSurfaceDestroy(&flipped));
    PetscFunctionReturn(0);
}

/** @brief Whether a cell centre is in the fluid, from the shape's formula. */
typedef PetscBool (*InFluidFn)(Cmpnts centre);

/** @brief The centre of a cell of the uniform unit-cube grid, for any index. */
static Cmpnts UniformCentre(const UserCtx *user, PetscInt i, PetscInt j, PetscInt k)
{
    return Point((i - 0.5) / (user->IM - 1), (j - 0.5) / (user->JM - 1), (k - 0.5) / (user->KM - 1));
}

/** @brief The type a cell of the unit-cube grid should have before pockets are filled, from the shape's formula. */
static CellType ExpectedType(const UserCtx *user, InFluidFn in_fluid, PetscInt i, PetscInt j, PetscInt k)
{
    const PetscInt last[3] = {user->IM - 1, user->JM - 1, user->KM - 1};
    if (!in_fluid(UniformCentre(user, i, j, k))) return CELL_SOLID;
    for (PetscInt kk = k - 1; kk <= k + 1; ++kk)
        for (PetscInt jj = j - 1; jj <= j + 1; ++jj)
            for (PetscInt ii = i - 1; ii <= i + 1; ++ii) {
                /* Beyond a domain face there is no cell, except along the periodic k axis. */
                if (ii < 1 || ii > last[0] || jj < 1 || jj > last[1]) continue;
                if (!user->simCtx->k_periodic && (kk < 1 || kk > last[2])) continue;
                if (!in_fluid(UniformCentre(user, ii, jj, kk))) return CELL_IMMERSED_BOUNDARY;
            }
    return CELL_FLUID;
}

/**
 * @brief Compare every owned cell's type with the shape's formula, returning the global counts by
 *        type. A fluid cell may be typed next to the body only as a pocket: more than three of its
 *        face neighbours are not fluid.
 */
static PetscErrorCode AssertTypes(UserCtx *user, InFluidFn in_fluid, PetscInt counts[3], PetscInt *pockets)
{
    const PetscReal ***cell_type;
    PetscInt           lo[3], hi[3], wrong = 0;

    PetscFunctionBeginUser;
    counts[0] = counts[1] = counts[2] = *pockets = 0;
    GetOwnedInteriorCellBounds(&user->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k) {
        for (PetscInt j = lo[1]; j < hi[1]; ++j) {
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const CellType expected = ExpectedType(user, in_fluid, i, j, k), found = (CellType)cell_type[k][j][i];
                const PetscInt blocked = (cell_type[k][j][i - 1] > 0) + (cell_type[k][j][i + 1] > 0) + (cell_type[k][j - 1][i] > 0) +
                                         (cell_type[k][j + 1][i] > 0) + (cell_type[k - 1][j][i] > 0) + (cell_type[k + 1][j][i] > 0);
                counts[found]++;
                if (expected == CELL_FLUID && blocked > 3) { wrong += (found != CELL_IMMERSED_BOUNDARY); (*pockets)++; }
                else wrong += (found != expected);
            }
        }
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &wrong, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, counts, 3, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, pockets, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertIntEqual(0, wrong, "cells whose type is not the shape's"));
    PetscFunctionReturn(0);
}

/**
 * @brief Check every boundary cell's record: unit normal, surface point one wall distance back
 *        along it, donors that are not solid with weights summing to 1, and, with three donors,
 *        a donor point on the normal, so that a linear field is interpolated exactly.
 */
static PetscErrorCode AssertDonors(UserCtx *user, PetscReal surface_tolerance, InFluidFn in_fluid)
{
    const Cmpnts    ***cent;
    const PetscReal ***cell_type;
    PetscInt           full = 0;

    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lCent, (void *)&cent));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const Cmpnts                       centre = cent[cell->k][cell->j][cell->i], s = cell->surface_point, m = cell->normal;
        Cmpnts                             mean = {0.0, 0.0, 0.0};
        PetscReal                          total = 0.0;

        PetscCall(PicurvAssertRealNear(1.0, m.x * m.x + m.y * m.y + m.z * m.z, 1.0e-12, "the normal's length"));
        PetscCall(PicurvAssertRealNear(centre.x, s.x + cell->wall_distance * m.x, 1.0e-12, "the cell lies on its normal (x)"));
        PetscCall(PicurvAssertRealNear(centre.y, s.y + cell->wall_distance * m.y, 1.0e-12, "the cell lies on its normal (y)"));
        PetscCall(PicurvAssertRealNear(centre.z, s.z + cell->wall_distance * m.z, 1.0e-12, "the cell lies on its normal (z)"));
        PetscCall(PicurvAssertBool((PetscBool)(in_fluid(Point(s.x + surface_tolerance * m.x, s.y + surface_tolerance * m.y, s.z + surface_tolerance * m.z)) &&
                                               !in_fluid(Point(s.x - surface_tolerance * m.x, s.y - surface_tolerance * m.y, s.z - surface_tolerance * m.z))),
                                   "the surface point separates fluid from solid along the normal"));
        PetscCall(PicurvAssertBool((PetscBool)(cell->num_donors >= 1 && cell->donor_distance >= cell->wall_distance), "a donor no nearer the wall"));
        for (PetscInt d = 0; d < cell->num_donors; ++d) {
            const PetscInt *c = cell->donor_cells[d];
            PetscCall(PicurvAssertBool((PetscBool)(!CellIsSolid(cell_type[c[2]][c[1]][c[0]]) || cell->donor_weights[d] < 1.0e-5), "a donor must not be solid"));
            PetscCall(PicurvAssertBool((PetscBool)(PetscAbsInt(c[0] - cell->i) <= 1 && PetscAbsInt(c[1] - cell->j) <= 1 && PetscAbsInt(c[2] - cell->k) <= 1),
                                       "a donor must be a neighbour"));
            total += cell->donor_weights[d];
            mean.x += cell->donor_weights[d] * cent[c[2]][c[1]][c[0]].x;
            mean.y += cell->donor_weights[d] * cent[c[2]][c[1]][c[0]].y;
            mean.z += cell->donor_weights[d] * cent[c[2]][c[1]][c[0]].z;
        }
        PetscCall(PicurvAssertRealNear(1.0, total, 1.0e-12, "the donor weights' sum"));
        if (cell->num_donors < 3) continue;
        full++;
        PetscCall(PicurvAssertRealNear(s.x + cell->donor_distance * m.x, mean.x, 1.0e-7, "the donor point (x)"));
        PetscCall(PicurvAssertRealNear(s.y + cell->donor_distance * m.y, mean.y, 1.0e-7, "the donor point (y)"));
        PetscCall(PicurvAssertRealNear(s.z + cell->donor_distance * m.z, mean.z, 1.0e-7, "the donor point (z)"));
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lCent, (void *)&cent));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &full, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertBool((PetscBool)(full > 0), "some cells must have three donors"));
    PetscFunctionReturn(0);
}

/** @brief Outside the sphere of radius 0.29 at (0.49, 0.52, 0.47). */
static PetscBool OutsideSphere(Cmpnts p)
{
    const PetscReal x = p.x - 0.49, y = p.y - 0.52, z = p.z - 0.47;
    return (PetscBool)(x * x + y * y + z * z > 0.29 * 0.29);
}

/**
 * @brief Around a sphere, on two multigrid levels: the distance, every cell's type, the counts,
 *        the donors, and a coarse cell blocked exactly where it covers no fluid.
 */
static PetscErrorCode TestSphereInBox(void)
{
    const char *const  sides[] = {"outside"};
    ImmersedSurface    sphere;
    BodyFixture        f;
    PetscInt           counts[3], pockets, lo[3], hi[3], wrong = 0, solid = 0;
    const PetscReal ***distance, ***fine, ***coarse_type;
    UserCtx           *coarse;

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&sphere, Point(0.49, 0.52, 0.47), 0.29));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 25\n-jm 21\n-km 17\n-mg_level 2\n", 1, &sphere, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertTypes(f.user, OutsideSphere, counts, &pockets));
    PetscCall(PicurvAssertBool((PetscBool)(f.simCtx->immersedBodies[0].solid_cells == counts[CELL_SOLID]), "the body's solid cells"));
    PetscCall(PicurvAssertBool((PetscBool)(f.simCtx->immersedBodies[0].boundary_cells == counts[CELL_IMMERSED_BOUNDARY]), "the body's boundary cells"));
    PetscCall(PicurvAssertBool((PetscBool)(f.simCtx->immersedBodies[0].pocket_cells == pockets), "the body's pocket cells"));
    PetscCall(PicurvAssertBool((PetscBool)(f.simCtx->immersedBodies[0].reduced_donor_cells == 0), "a convex body leaves every cell three donors"));
    PetscCall(AssertDonors(f.user, 1.0e-3, OutsideSphere));

    GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->SurfaceDistance, (void *)&distance));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const Cmpnts    p = UniformCentre(f.user, i, j, k);
                const PetscReal r = PetscSqrtReal(PetscSqr(p.x - 0.49) + PetscSqr(p.y - 0.52) + PetscSqr(p.z - 0.47));
                PetscCall(PicurvAssertRealNear(r - 0.29, distance[k][j][i], 6.0e-4, "the distance to the sphere"));
            }
    PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->SurfaceDistance, (void *)&distance));

    coarse = &f.simCtx->usermg.mgctx[0].user[0];
    GetOwnedInteriorCellBounds(&coarse->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&fine));
    PetscCall(DMDAVecGetArrayRead(coarse->da, coarse->lCellType, (void *)&coarse_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                PetscInt fluid = 0;
                for (int c = 0; c < 8; ++c) fluid += fine[2 * k - (c >> 2)][2 * j - ((c >> 1) & 1)][2 * i - (c & 1)] == CELL_FLUID;
                wrong += (coarse_type[k][j][i] == CELL_FLUID) != (fluid > 0);
                solid += coarse_type[k][j][i] != CELL_FLUID;
            }
    PetscCall(DMDAVecRestoreArrayRead(coarse->da, coarse->lCellType, (void *)&coarse_type));
    PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&fine));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &wrong, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &solid, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertIntEqual(0, wrong, "coarse cells whose type disagrees with the cells they cover"));
    PetscCall(PicurvAssertBool((PetscBool)(solid > 0), "the coarse level must see the body"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Inside the pipe of radius 0.41 about (0.5, 0.5) and outside the rod of radius 0.11 at (0.46, 0.53). */
static PetscBool InPipeAroundRod(Cmpnts p)
{
    return (PetscBool)(PetscSqr(p.x - 0.5) + PetscSqr(p.y - 0.5) < 0.41 * 0.41 &&
                       PetscSqr(p.x - 0.46) + PetscSqr(p.y - 0.53) > 0.11 * 0.11);
}

/**
 * @brief Two bodies along a periodic axis, one holding the fluid inside and one outside it: a cell
 *        is fluid only where both allow it, each boundary cell belongs to the nearer wall, and the
 *        types and donors do not change along the axis, its two ends included.
 */
static PetscErrorCode TestPipeAroundRodAcrossPeriodicSpan(void)
{
    const char *const  sides[] = {"inside", "outside"};
    ImmersedSurface    surfaces[2];
    BodyFixture        f;
    PetscInt           counts[3], pockets, lo[3], hi[3], uneven = 0;
    const PetscReal ***cell_type;

    PetscFunctionBeginUser;
    PetscCall(CylinderSurface(&surfaces[0], Point(0.5, 0.5, 0.5), 0.41, -0.9, 0.9));
    PetscCall(CylinderSurface(&surfaces[1], Point(0.46, 0.53, 0.5), 0.11, -0.9, 0.9));
    PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, "-im 29\n-jm 29\n-km 13\n", 2, surfaces, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertTypes(f.user, InPipeAroundRod, counts, &pockets));
    PetscCall(AssertDonors(f.user, 2.0e-3, InPipeAroundRod));
    PetscCall(PicurvAssertBool((PetscBool)(f.simCtx->immersedBodies[0].boundary_cells > 0 && f.simCtx->immersedBodies[1].boundary_cells > 0 &&
                                           f.simCtx->immersedBodies[0].boundary_cells + f.simCtx->immersedBodies[1].boundary_cells ==
                                               counts[CELL_IMMERSED_BOUNDARY]), "each boundary cell belongs to one of the bodies"));
    for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
        const Cmpnts    p = UniformCentre(f.user, cell->i, cell->j, cell->k);
        const PetscReal to_pipe = 0.41 - PetscSqrtReal(PetscSqr(p.x - 0.5) + PetscSqr(p.y - 0.5));
        const PetscReal to_rod = PetscSqrtReal(PetscSqr(p.x - 0.46) + PetscSqr(p.y - 0.53)) - 0.11;
        if (PetscAbsReal(to_pipe - to_rod) > 1.0e-3)
            PetscCall(PicurvAssertIntEqual(to_pipe < to_rod ? 0 : 1, cell->body, "the nearer body owns the cell"));
        PetscCall(PicurvAssertRealNear(0.0, cell->normal.z, 1.0e-6, "no normal leans along the span"));
        PetscCall(PicurvAssertIntEqual(3, cell->num_donors, "the periodic ends must not cost a donor"));
    }
    GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i)
                uneven += (cell_type[k][j][i] != cell_type[k - 1][j][i]) + (cell_type[k][j][i] != cell_type[k + 1][j][i]);
    PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &uneven, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertIntEqual(0, uneven, "types that change along the span or its periodic planes"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Outside the box [-1, 0.42] x [-1, 0.37] x [-1, 2] that covers a corner of the domain. */
static PetscBool OutsideCornerBox(Cmpnts p)
{
    return (PetscBool)(p.x > 0.42 || p.y > 0.37);
}

/**
 * @brief A block set into a corner of the domain, whose boundary cells reach the domain faces: each
 *        still gets a donor in the interior, and the donors beside its own convex edge stay valid.
 */
static PetscErrorCode TestBlockAgainstDomainFaces(void)
{
    const char *const sides[] = {"outside"};
    ImmersedSurface   box;
    BodyFixture       f;
    PetscInt          counts[3], pockets;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&box, Point(-1.0, -1.0, -1.0), Point(0.42, 0.37, 2.0)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 13\n", 1, &box, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertTypes(f.user, OutsideCornerBox, counts, &pockets));
    PetscCall(AssertDonors(f.user, 1.0e-6, OutsideCornerBox));
    PetscCall(PicurvAssertRealNear(0.42 + 0.37, f.simCtx->immersedBodies[0].wetted_area, 1.0e-12, "only its two sides in the domain count"));
    for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
        for (PetscInt d = 0; d < cell->num_donors; ++d)
            for (int a = 0; a < 3; ++a)
                PetscCall(PicurvAssertBool((PetscBool)(cell->donor_cells[d][a] >= 1 && cell->donor_cells[d][a] <= 12), "a donor inside the domain"));
    }
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Outside the sphere of radius 0.44 at (0.5, 0.5, 0.5), which nearly reaches the domain's ends. */
static PetscBool OutsideLargeSphere(Cmpnts p)
{
    return (PetscBool)(PetscSqr(p.x - 0.5) + PetscSqr(p.y - 0.5) + PetscSqr(p.z - 0.5) > 0.44 * 0.44);
}

/**
 * @brief A body beside a periodic seam: the cells between it and the seam keep three donors, some of
 *        them across it.
 */
static PetscErrorCode TestDonorsAcrossPeriodicSeam(void)
{
    const char *const sides[] = {"outside"};
    ImmersedSurface   sphere;
    BodyFixture       f;
    PetscInt          across = 0;

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&sphere, Point(0.5, 0.5, 0.5), 0.44));
    PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, "-im 25\n-jm 25\n-km 13\n", 1, &sphere, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertDonors(f.user, 2.0e-3, OutsideLargeSphere));
    for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
        if (cell->i < 11 || cell->i > 14 || cell->j < 11 || cell->j > 14) continue;
        PetscCall(PicurvAssertIntEqual(3, cell->num_donors, "a cell between the sphere and the seam"));
        across += (cell->donor_cells[0][2] == 0 || cell->donor_cells[0][2] == 13);
    }
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &across, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertIntEqual(32, across, "cells whose donors lie across the seam"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Above z = 0.5, or in the square hole [4/12, 7/12]^2 below it. */
static PetscBool AboveBlockWithHole(Cmpnts p)
{
    return (PetscBool)(p.z > 0.5 || (p.x > 4.0 / 12.0 && p.x < 7.0 / 12.0 && p.y > 4.0 / 12.0 && p.y < 7.0 / 12.0));
}

/**
 * @brief A hole three cells wide in a block built from four overlapping bodies. The row of cells down
 *        its middle touches no solid cell but is shut in on four sides, so it becomes boundary cells;
 *        inside the hole, a donor is found that is not solid.
 */
static PetscErrorCode TestPocketInBlock(void)
{
    const char *const sides[] = {"outside", "outside", "outside", "outside"};
    ImmersedSurface   box[4];
    BodyFixture       f;
    PetscInt          counts[3], pockets;
    PetscInt64        found = 0, reduced = 0;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&box[0], Point(-1, -1, -1), Point(4.0 / 12.0, 2, 0.5)));
    PetscCall(BoxSurface(&box[1], Point(7.0 / 12.0, -1, -1), Point(2, 2, 0.5)));
    PetscCall(BoxSurface(&box[2], Point(-1, -1, -1), Point(2, 4.0 / 12.0, 0.5)));
    PetscCall(BoxSurface(&box[3], Point(-1, 7.0 / 12.0, -1), Point(2, 2, 0.5)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 13\n", 4, box, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertTypes(f.user, AboveBlockWithHole, counts, &pockets));
    PetscCall(PicurvAssertIntEqual(7, pockets, "the cells down the middle of the hole, and the one at its mouth"));
    for (int n = 0; n < 4; ++n) {
        found += f.simCtx->immersedBodies[n].pocket_cells;
        reduced += f.simCtx->immersedBodies[n].reduced_donor_cells;
    }
    PetscCall(PicurvAssertIntEqual(7, (PetscInt)found, "the bodies' pocket cells"));
    PetscCall(PicurvAssertIntEqual(0, (PetscInt)reduced, "no cell in or around the hole may lose a donor"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Outside the spheres of radius 0.22 at (0.27, 0.5, 0.5) and (0.73, 0.59, 0.55), about one cell apart. */
static PetscBool OutsideNearSpheres(Cmpnts p)
{
    return (PetscBool)(PetscSqr(p.x - 0.27) + PetscSqr(p.y - 0.5) + PetscSqr(p.z - 0.5) > 0.22 * 0.22 &&
                       PetscSqr(p.x - 0.73) + PetscSqr(p.y - 0.59) + PetscSqr(p.z - 0.55) > 0.22 * 0.22);
}

/**
 * @brief Where two bodies are close, the normal of one ends in the other: a cell may lose donors,
 *        but only if no way of cutting the crossed quadrilateral avoids the solid cells, and the
 *        donors kept are not solid.
 */
static PetscErrorCode TestNarrowGapBetweenBodies(void)
{
    const char *const  sides[] = {"outside", "outside"};
    ImmersedSurface    spheres[2];
    BodyFixture        f;
    const Cmpnts    ***cent;
    const PetscReal ***cell_type;
    PetscInt           reduced = 0;

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&spheres[0], Point(0.27, 0.5, 0.5), 0.22));
    PetscCall(SphereSurface(&spheres[1], Point(0.73, 0.59, 0.55), 0.22));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 25\n-jm 25\n-km 25\n", 2, spheres, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertDonors(f.user, 2.0e-3, OutsideNearSpheres));
    PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->lCent, (void *)&cent));
    PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
        const PetscInt  at[3] = {cell->i, cell->j, cell->k};
        const PetscReal m[3] = {cell->normal.x, cell->normal.y, cell->normal.z};
        PetscReal       u[2];
        PetscInt        a = 0, solid[2][2], corner[3];

        if (cell->num_donors == 3) continue;
        /* Beside a domain face the normal can leave the domain, which costs donors on its own. */
        if (at[0] == 1 || at[0] == 24 || at[1] == 1 || at[1] == 24 || at[2] == 1 || at[2] == 24) continue;
        reduced++;
        /* On this uniform cubic grid the normal leaves through the side of its largest component. The
           solid corners of the quadrilateral it crosses there must include the corner nearest the
           crossing, which is a corner of either cut: only then is losing a donor forced. */
        for (int b = 1; b < 3; ++b) if (PetscAbsReal(m[b]) > PetscAbsReal(m[a])) a = b;
        for (int b = 0; b < 2; ++b) u[b] = PetscAbsReal(m[(a + 1 + b) % 3] / m[a]);
        for (int p = 0; p < 2; ++p)
            for (int q = 0; q < 2; ++q) {
                corner[a] = at[a] + (m[a] > 0 ? 1 : -1);
                corner[(a + 1) % 3] = at[(a + 1) % 3] + p * (m[(a + 1) % 3] > 0 ? 1 : -1);
                corner[(a + 2) % 3] = at[(a + 2) % 3] + q * (m[(a + 2) % 3] > 0 ? 1 : -1);
                solid[p][q] = CellIsSolid(cell_type[corner[2]][corner[1]][corner[0]]);
            }
        /* The two triangles that hold (u0, u1): one per diagonal. Each must have a solid corner. */
        PetscCall(PicurvAssertBool((PetscBool)((solid[0][0] || solid[1][1] || (u[0] > u[1] ? solid[1][0] : solid[0][1])) &&
                                               (solid[1][0] || solid[0][1] || (u[0] + u[1] < 1.0 ? solid[0][0] : solid[1][1]))),
                                   "a donor is lost only when both cuts have a solid corner"));
    }
    PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->lCent, (void *)&cent));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &reduced, 1, MPIU_INT, MPI_SUM, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertBool((PetscBool)(reduced > 0), "the gap must cost some cells a donor"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Beyond the box [-1, 5.5/12] x [-1, 5.5/12] x [-1, 2], whose faces pass through cell centres. */
static PetscBool OutsideAlignedBox(Cmpnts p)
{
    return (PetscBool)(p.x > 5.5 / 12.0 + 1.0e-9 || p.y > 5.5 / 12.0 + 1.0e-9);
}

/**
 * @brief Walls that pass through rows of cell centres, up to round-off: every such cell is solid,
 *        so the body stays flat, for the fluid outside it.
 */
static PetscErrorCode TestWallThroughCellCentres(void)
{
    const char *const sides[] = {"outside"};
    ImmersedSurface   box;
    BodyFixture       f;
    PetscInt          counts[3], pockets;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&box, Point(-1.0, -1.0, -1.0), Point(5.5 / 12.0 + 3.0e-16, 5.5 / 12.0 - 3.0e-16, 2.0)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 13\n", 1, &box, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(AssertTypes(f.user, OutsideAlignedBox, counts, &pockets));
    PetscCall(PicurvAssertIntEqual(6 * 6 * 12, counts[CELL_SOLID], "the solid cells of the aligned box"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Set up one box body and return the error SetupImmersedBodies() gives. */
static PetscErrorCode SetupErrorForBox(const char *bcs, Cmpnts low, Cmpnts high, const char *side, PetscErrorCode *error)
{
    const char *const sides[] = {side};
    ImmersedSurface   box;
    BodyFixture       f;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&box, low, high));
    PetscCall(BuildBodyFixture(&f, bcs, "-im 13\n-jm 13\n-km 13\n", 1, &box, sides));
    PetscCall(PetscPushErrorHandler(PetscReturnErrorHandler, NULL));
    *error = SetupImmersedBodies(f.simCtx);
    PetscCall(PetscPopErrorHandler());
    if (*error == 0) PetscCall(DestroyBodyFixture(&f));
    PetscCall(PetscOptionsClear(NULL));
    PetscFunctionReturn(0);
}

/**
 * @brief A wall across the domain leaves two fluid regions and is refused, across a rank seam or not;
 *        the same wall leaves one region when the axis it blocks is periodic; a body that takes every
 *        cell is refused.
 */
static PetscErrorCode TestSeparatedFluidIsRefused(void)
{
    PetscErrorCode error;

    PetscFunctionBeginUser;
    PetscCall(SetupErrorForBox(NULL, Point(-1, -1, 0.4), Point(2, 2, 0.6), "outside", &error));
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_USER_INPUT, (PetscInt)error, "a wall across the domain must be refused"));
    PetscCall(SetupErrorForBox(NULL, Point(-1, 0.4, -1), Point(2, 0.6, 2), "outside", &error));
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_USER_INPUT, (PetscInt)error, "a wall across another axis must be refused"));
    PetscCall(SetupErrorForBox(PERIODIC_SPAN_BCS, Point(-1, -1, 0.4), Point(2, 2, 0.6), "outside", &error));
    PetscCall(PicurvAssertIntEqual(0, (PetscInt)error, "the periodic seam joins the two sides of the wall"));
    PetscCall(SetupErrorForBox(NULL, Point(-1, -1, -1), Point(2, 2, 2), "outside", &error));
    PetscCall(PicurvAssertIntEqual(PETSC_ERR_USER_INPUT, (PetscInt)error, "a body that takes every cell must be refused"));
    PetscFunctionReturn(0);
}

/**
 * @brief A fresh start leaves the solid cells at rest and no flow between them, and keeps the initial
 *        velocity away from the body.
 */
static PetscErrorCode TestInitialVelocityStaysOutOfTheBody(void)
{
    const char *const  sides[] = {"outside"};
    ImmersedSurface    sphere;
    BodyFixture        f;
    const Cmpnts    ***ucont, ***ucat;
    const PetscReal ***cell_type;
    PetscReal          inside = 0.0, elsewhere = 0.0;
    PetscInt           lo[3], hi[3];

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&sphere, Point(0.49, 0.52, 0.47), 0.29));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 17\n-jm 17\n-km 17\n", 1, &sphere, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(VecSet(f.user->Ucat, 3.0));
    PetscCall(InitializeEulerianState(f.simCtx));
    GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
    PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->lUcont, (void *)&ucont));
    PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->lUcat, (void *)&ucat));
    PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                if (CellIsSolid(cell_type[k][j][i])) {
                    inside += PetscAbsReal(ucat[k][j][i].x) + PetscAbsReal(ucat[k][j][i].y) + PetscAbsReal(ucat[k][j][i].z);
                    if (CellIsSolid(cell_type[k][j][i + 1])) inside += PetscAbsReal(ucont[k][j][i].x);
                    if (CellIsSolid(cell_type[k][j + 1][i])) inside += PetscAbsReal(ucont[k][j][i].y);
                    if (CellIsSolid(cell_type[k + 1][j][i])) inside += PetscAbsReal(ucont[k][j][i].z);
                } else if (CellIsFluid(cell_type[k][j][i]) && CellIsFluid(cell_type[k + 1][j][i])) {
                    elsewhere = PetscMax(elsewhere, PetscAbsReal(ucont[k][j][i].z));
                }
            }
    PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->lUcat, (void *)&ucat));
    PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->lUcont, (void *)&ucont));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &inside, 1, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &elsewhere, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertRealNear(0.0, inside, 0.0, "velocity and flux inside the body"));
    PetscCall(PicurvAssertRealNear(1.5 / 256.0, elsewhere, 1.0e-12, "the initial flux away from the body"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief A velocity given at a point. */
typedef Cmpnts (*VelocityFn)(Cmpnts point);

/** @brief Set `Ucont` and `lUcont` on the unit-cube grid from the velocity at each face's centre. */
static PetscErrorCode SetFluxesFromVelocity(UserCtx *user, VelocityFn velocity)
{
    const FieldId       fields[] = {FIELD_ID_UCONT};
    const DMDALocalInfo info = user->info;
    const Cmpnts     ***csi, ***eta, ***zet;
    Cmpnts           ***ucont;

    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lCsi, (void *)&csi));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lEta, (void *)&eta));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lZet, (void *)&zet));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucont, &ucont));
    for (PetscInt k = info.zs; k < PetscMin(info.zs + info.zm, info.mz - 1); ++k)
        for (PetscInt j = info.ys; j < PetscMin(info.ys + info.ym, info.my - 1); ++j)
            for (PetscInt i = info.xs; i < PetscMin(info.xs + info.xm, info.mx - 1); ++i) {
                const Cmpnts centre = UniformCentre(user, i, j, k), corner = {(PetscReal)i / (user->IM - 1), (PetscReal)j / (user->JM - 1), (PetscReal)k / (user->KM - 1)};
                const Cmpnts at_i = velocity(Point(corner.x, centre.y, centre.z)), at_j = velocity(Point(centre.x, corner.y, centre.z));
                const Cmpnts at_k = velocity(Point(centre.x, centre.y, corner.z));
                ucont[k][j][i].x = at_i.x * csi[k][j][i].x + at_i.y * csi[k][j][i].y + at_i.z * csi[k][j][i].z;
                ucont[k][j][i].y = at_j.x * eta[k][j][i].x + at_j.y * eta[k][j][i].y + at_j.z * eta[k][j][i].z;
                ucont[k][j][i].z = at_k.x * zet[k][j][i].x + at_k.y * zet[k][j][i].y + at_k.z * zet[k][j][i].z;
            }
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lZet, (void *)&zet));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lEta, (void *)&eta));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lCsi, (void *)&csi));
    PetscCall(SynchronizePeriodicStaggeredFields(user, 1, fields));
    PetscFunctionReturn(0);
}

/** @brief The largest difference of `Ucat` from a velocity over the boundary cells. */
static PetscErrorCode BoundaryCellError(UserCtx *user, VelocityFn velocity, PetscReal *error)
{
    const Cmpnts ***ucat;

    PetscFunctionBeginUser;
    *error = 0.0;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (void *)&ucat));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const Cmpnts exact = velocity(UniformCentre(user, cell->i, cell->j, cell->k)), found = ucat[cell->k][cell->j][cell->i];
        *error = PetscMax(*error, PetscMax(PetscAbsReal(found.x - exact.x), PetscMax(PetscAbsReal(found.y - exact.y), PetscAbsReal(found.z - exact.z))));
    }
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (void *)&ucat));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, error, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
    PetscFunctionReturn(0);
}

/** @brief Distance of a point from the wall x cos 30 + y sin 30 = 0.45, positive in the fluid. */
static PetscReal ObliqueWallDistance(Cmpnts point)
{
    return point.x * PetscCosReal(PETSC_PI / 6.0) + point.y * PetscSinReal(PETSC_PI / 6.0) - 0.45;
}

/** @brief A block whose one face in the domain is the oblique wall; the others lie far outside. */
static PetscErrorCode ObliqueWallSurface(ImmersedSurface *wall)
{
    PetscFunctionBeginUser;
    PetscCall(BoxSurface(wall, Point(-4.0, -4.0, -4.0), Point(0.45, 4.0, 4.0)));
    for (PetscInt n = 0; n < wall->num_vertices; ++n) {
        const Cmpnts vertex = wall->vertices[n];
        wall->vertices[n].x = vertex.x * PetscCosReal(PETSC_PI / 6.0) - vertex.y * PetscSinReal(PETSC_PI / 6.0);
        wall->vertices[n].y = vertex.x * PetscSinReal(PETSC_PI / 6.0) + vertex.y * PetscCosReal(PETSC_PI / 6.0);
    }
    PetscFunctionReturn(0);
}

/** @brief A shear flow along the oblique wall, at rest on it. */
static Cmpnts ObliqueShear(Cmpnts point)
{
    const PetscReal distance = ObliqueWallDistance(point);
    return Point(-PetscSinReal(PETSC_PI / 6.0) * distance, PetscCosReal(PETSC_PI / 6.0) * distance, 0.7 * distance);
}

/**
 * @brief Beside a wall oblique to the grid, a linear shear is the exact result: starting from no
 *        velocity at the wall, one call comes within a fiftieth of it and further calls reach
 *        round-off. The fluxes of the fluid's own faces do not change.
 */
static PetscErrorCode TestShearBesideObliqueWall(void)
{
    const char *const sides[] = {"outside"};
    ImmersedSurface   wall;
    BodyFixture       f;
    PetscReal         error;
    Vec               exact_flux;

    PetscFunctionBeginUser;
    PetscCall(ObliqueWallSurface(&wall));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 9\n", 1, &wall, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(SetFluxesFromVelocity(f.user, ObliqueShear));
    PetscCall(VecDuplicate(f.user->Ucont, &exact_flux));
    PetscCall(VecCopy(f.user->Ucont, exact_flux));
    PetscCall(ZeroImmersedBodyVelocity(f.user, f.user->Ucont, f.user->Ucat));
    PetscCall(UpdateLocalGhosts(f.user, FIELD_ID_UCONT));
    PetscCall(Contra2Cart(f.user));
    PetscCall(ReconstructImmersedVelocity(f.user, PETSC_TRUE));
    PetscCall(BoundaryCellError(f.user, ObliqueShear, &error));
    PetscCall(PicurvAssertBool((PetscBool)(error > 1.0e-9 && error < 0.02 * 0.2), "one call comes close to the shear"));
    for (int call = 0; call < 12; ++call) PetscCall(ReconstructImmersedVelocity(f.user, PETSC_TRUE));
    PetscCall(BoundaryCellError(f.user, ObliqueShear, &error));
    PetscCall(PicurvAssertRealNear(0.0, error, 1.0e-12, "repeated calls reach the shear"));
    {
        const PetscReal ***cell_type;
        const Cmpnts    ***found, ***exact;
        PetscInt           lo[3], hi[3];
        GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
        PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
        PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->Ucont, (void *)&found));
        PetscCall(DMDAVecGetArrayRead(f.user->fda, exact_flux, (void *)&exact));
        for (PetscInt k = lo[2]; k < hi[2]; ++k)
            for (PetscInt j = lo[1]; j < hi[1]; ++j)
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    /* Solid cells' faces with each other keep no flux, and a boundary cell's face on the
                       domain is its handler's; every other one has the shear's. */
                    if (CellIsSolid(cell_type[k][j][i])) continue;
                    if (i < f.user->info.mx - 2 && !CellIsSolid(cell_type[k][j][i + 1])) PetscCall(PicurvAssertRealNear(exact[k][j][i].x, found[k][j][i].x, 1.0e-13, "flux along i"));
                    if (j < f.user->info.my - 2 && !CellIsSolid(cell_type[k][j + 1][i])) PetscCall(PicurvAssertRealNear(exact[k][j][i].y, found[k][j][i].y, 1.0e-13, "flux along j"));
                    if (k < f.user->info.mz - 2 && !CellIsSolid(cell_type[k + 1][j][i])) PetscCall(PicurvAssertRealNear(exact[k][j][i].z, found[k][j][i].z, 1.0e-13, "flux along k"));
                }
        PetscCall(DMDAVecRestoreArrayRead(f.user->fda, exact_flux, (void *)&exact));
        PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->Ucont, (void *)&found));
        PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
    }
    PetscCall(VecDestroy(&exact_flux));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Flow beside the wall x = 0.3 at rest: along it linear in distance, into it with distance squared. */
static Cmpnts FlowOntoWall(Cmpnts point)
{
    const PetscReal distance = point.x - 0.3;
    return Point(-distance * distance, 0.8 * distance, 0.5 * distance);
}

/**
 * @brief Beside a wall along the grid, where each donor is one cell centre, a velocity that grows linearly
 *        along the wall and quadratically into it is reproduced from the fluid cells' values.
 */
static PetscErrorCode TestFlowOntoWall(void)
{
    const char *const sides[] = {"outside"};
    ImmersedSurface   wall;
    BodyFixture       f;
    Cmpnts         ***ucat;
    PetscInt          lo[3], hi[3];
    PetscReal         error;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&wall, Point(-1.0, -1.0, -1.0), Point(0.3, 2.0, 2.0)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 9\n-km 9\n", 1, &wall, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
    PetscCall(DMDAVecGetArray(f.user->fda, f.user->Ucat, &ucat));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) ucat[k][j][i] = FlowOntoWall(UniformCentre(f.user, i, j, k));
    PetscCall(DMDAVecRestoreArray(f.user->fda, f.user->Ucat, &ucat));
    PetscCall(ReconstructImmersedVelocity(f.user, PETSC_FALSE));
    PetscCall(BoundaryCellError(f.user, FlowOntoWall, &error));
    PetscCall(PicurvAssertRealNear(0.0, error, 1.0e-12, "the flow onto a wall at rest"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Turning about the axis (0.5, 0.52) along z, 3 radians a second at t = 0. */
static Cmpnts Turning(Cmpnts point)
{
    return Point(-3.0 * (point.y - 0.52), 3.0 * (point.x - 0.5), 0.0);
}

/** @brief The same turning at the step's later time, 4 radians a second. */
static Cmpnts FasterTurning(Cmpnts point)
{
    return Point(-4.0 * (point.y - 0.52), 4.0 * (point.x - 0.5), 0.0);
}

/**
 * @brief Fluid turning with the cylinder that holds it, across a periodic span, is the exact result, and
 *        follows a surface speed that changes with time; a cylinder told to turn about another axis,
 *        which would carry its surface through itself, is refused.
 */
static PetscErrorCode TestTurningWithTheCylinder(void)
{
    static const char *const surface_velocity =
        "-im 17\n-jm 17\n-km 9\n-immersed_body_0_surface_velocity_frame cartesian\n"
        "-immersed_body_0_surface_velocity_expr_0 \"-(3 + t)*(y - 0.52)\"\n"
        "-immersed_body_0_surface_velocity_expr_1 \"(3 + t)*(x - %s)\"\n-immersed_body_0_surface_velocity_expr_2 0\n";
    const char *const sides[] = {"inside"};
    PetscErrorCode    refusal;
    PetscReal         error;

    PetscFunctionBeginUser;
    for (int about_own_axis = 1; about_own_axis >= 0; --about_own_axis) {
        ImmersedSurface cylinder;
        BodyFixture     f;
        char            options[1024];

        PetscCall(PetscSNPrintf(options, sizeof(options), surface_velocity, about_own_axis ? "0.5" : "0.1"));
        PetscCall(CylinderSurface(&cylinder, Point(0.5, 0.52, 0.5), 0.4, -0.9, 0.9));
        PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, options, 1, &cylinder, sides));
        PetscCall(SetupImmersedBodies(f.simCtx));
        if (!about_own_axis) {
            PetscCall(PetscPushErrorHandler(PetscReturnErrorHandler, NULL));
            refusal = ReconstructImmersedVelocity(f.user, PETSC_TRUE);
            PetscCall(PetscPopErrorHandler());
            PetscCall(PicurvAssertIntEqual(PETSC_ERR_USER_INPUT, (PetscInt)refusal, "a surface carried through itself must be refused"));
            PetscCall(PetscOptionsClear(NULL));
            continue;
        }
        for (int later = 0; later < 2; ++later) {
            f.simCtx->step = later;
            f.simCtx->ti = later;
            PetscCall(SetFluxesFromVelocity(f.user, later ? FasterTurning : Turning));
            PetscCall(ZeroImmersedBodyVelocity(f.user, f.user->Ucont, f.user->Ucat));
            PetscCall(SynchronizePeriodicStaggeredFields(f.user, 1, (const FieldId[]){FIELD_ID_UCONT}));
            PetscCall(Contra2Cart(f.user));
            for (int call = 0; call < 12; ++call) PetscCall(ReconstructImmersedVelocity(f.user, PETSC_TRUE));
            PetscCall(BoundaryCellError(f.user, later ? FasterTurning : Turning, &error));
            PetscCall(PicurvAssertRealNear(0.0, error, 1.0e-11, "the fluid turns with the cylinder"));
        }
        PetscCall(DestroyBodyFixture(&f));
    }
    PetscFunctionReturn(0);
}

/** @brief A smooth velocity with a nonzero net flow through most closed surfaces. */
static Cmpnts UnevenVelocity(Cmpnts point)
{
    return Point(1.0 + PetscSinReal(5.0 * point.x + point.y), PetscCosReal(3.0 * point.y) * point.x, 0.5 + point.z * point.z);
}

/** @brief Two spheres so close that the boundary cells between them are each other's donors. */
static PetscErrorCode NearSpheres(ImmersedSurface spheres[2])
{
    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&spheres[0], Point(0.3, 0.5, 0.5), 0.18));
    PetscCall(SphereSurface(&spheres[1], Point(0.68, 0.57, 0.54), 0.18));
    PetscFunctionReturn(0);
}

/**
 * @brief The boundary conditions give bitwise the same fluxes and velocity whatever the boundary cells
 *        held before: the Newton-Krylov residual must depend on the fluxes alone.
 */
static PetscErrorCode TestVelocityDependsOnFluxesAlone(void)
{
    const char *const sides[] = {"outside", "outside"};
    const FieldId     cell_fields[] = {FIELD_ID_UCAT}, staggered_fields[] = {FIELD_ID_UCONT};
    ImmersedSurface   spheres[2];
    BodyFixture       f;
    Cmpnts         ***ucat;
    Vec               start, flux[2];
    PetscBool         same;

    PetscFunctionBeginUser;
    PetscCall(NearSpheres(spheres));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 13\n", 2, spheres, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(InitializeEulerianState(f.simCtx));
    PetscCall(SetFluxesFromVelocity(f.user, UnevenVelocity));
    PetscCall(VecDuplicate(f.user->Ucont, &start));
    PetscCall(VecCopy(f.user->Ucont, start));
    for (int trial = 0; trial < 2; ++trial) {
        PetscCall(VecCopy(start, f.user->Ucont));
        PetscCall(DMDAVecGetArray(f.user->fda, f.user->Ucat, &ucat));
        for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
            const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
            ucat[cell->k][cell->j][cell->i] = Point(1.0e3 * trial, 0.0, -1.0e3 * trial);
        }
        PetscCall(DMDAVecRestoreArray(f.user->fda, f.user->Ucat, &ucat));
        PetscCall(SynchronizePeriodicStaggeredFields(f.user, 1, staggered_fields));
        PetscCall(Contra2Cart(f.user));
        PetscCall(SynchronizePeriodicCellFields(f.user, 1, cell_fields));
        PetscCall(UpdateLocalGhosts(f.user, FIELD_ID_UCAT));
        PetscCall(ApplyBoundaryConditions(f.user));
        PetscCall(VecDuplicate(f.user->Ucont, &flux[trial]));
        PetscCall(VecCopy(f.user->Ucont, flux[trial]));
    }
    PetscCall(VecEqual(flux[0], flux[1], &same));
    PetscCall(PicurvAssertBool(same, "the fluxes must not depend on what the boundary cells held"));
    for (int trial = 0; trial < 2; ++trial) PetscCall(VecDestroy(&flux[trial]));
    PetscCall(VecDestroy(&start));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief The flux from the fluid into each body, summed over the faces of its boundary cells. */
static PetscErrorCode MeasureBodyFluxes(UserCtx *user, PetscReal net_flux[2])
{
    const Cmpnts    ***ucont;
    const PetscReal ***cell_type;

    PetscFunctionBeginUser;
    net_flux[0] = net_flux[1] = 0.0;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcont, (void *)&ucont));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const PetscInt i = cell->i, j = cell->j, k = cell->k;
        if (CellIsFluid(cell_type[k][j][i - 1])) net_flux[cell->body] += ucont[k][j][i - 1].x;
        if (CellIsFluid(cell_type[k][j][i + 1])) net_flux[cell->body] -= ucont[k][j][i].x;
        if (CellIsFluid(cell_type[k][j - 1][i])) net_flux[cell->body] += ucont[k][j - 1][i].y;
        if (CellIsFluid(cell_type[k][j + 1][i])) net_flux[cell->body] -= ucont[k][j][i].y;
        if (CellIsFluid(cell_type[k - 1][j][i])) net_flux[cell->body] += ucont[k - 1][j][i].z;
        if (CellIsFluid(cell_type[k + 1][j][i])) net_flux[cell->body] -= ucont[k][j][i].z;
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcont, (void *)&ucont));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, net_flux, 2, MPIU_REAL, MPI_SUM, PETSC_COMM_WORLD));
    PetscFunctionReturn(0);
}

/**
 * @brief Balancing leaves no net flux through either of two bodies, one of them beside a periodic seam
 *        whose face is counted once, and records what it removed.
 */
static PetscErrorCode TestBodyFluxesAreBalanced(void)
{
    const char *const sides[] = {"outside", "outside"};
    const FieldId     staggered_fields[] = {FIELD_ID_UCONT};
    ImmersedSurface   spheres[2];
    BodyFixture       f;
    PetscReal         before[2], after[2];

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&spheres[0], Point(0.36, 0.36, 0.27), 0.2));
    PetscCall(SphereSurface(&spheres[1], Point(0.7, 0.68, 0.5), 0.2));
    PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, "-im 17\n-jm 17\n-km 13\n", 2, spheres, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(SetFluxesFromVelocity(f.user, UnevenVelocity));
    PetscCall(MeasureBodyFluxes(f.user, before));
    PetscCall(BalanceImmersedBodyFlux(f.user));
    PetscCall(SynchronizePeriodicStaggeredFields(f.user, 1, staggered_fields));
    PetscCall(MeasureBodyFluxes(f.user, after));
    for (int body = 0; body < 2; ++body) {
        PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(before[body]) > 1.0e-3), "the uneven flow crosses the body"));
        PetscCall(PicurvAssertRealNear(before[body], f.simCtx->immersedBodies[body].net_flux, 1.0e-14, "the recorded net flux"));
        PetscCall(PicurvAssertRealNear(0.0, after[body], 1.0e-15, "the net flux after balancing"));
    }
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/**
 * @brief Two steps around two close spheres between an inlet and an outlet, by Picard and by Newton-Krylov: both
 *        give the same fluxes, every fluid cell conserves mass, those beside the body included, and no
 *        residual is left on the faces the body sets.
 */
static PetscErrorCode TestFlowSolversAgreeAroundSpheres(void)
{
    static const char *const solver_options[2] = {
        "-mom_solver_type DUALTIME_PICARD_JAMESON_RK\n-mom_max_pseudo_steps 400\n-mom_atol 1e-12\n-mom_rtol 1e-12\n-mom_resid_atol 1e-10\n",
        "-mom_solver_type newton_krylov\n-mom_nk_preconditioner_model frozen_momentum_jacobian\n-mom_nk_preconditioner_structure point_block\n"
        "-mom_nk_snes_rtol 1e-10\n-mom_nk_snes_atol 1e-13\n-mom_nk_ksp_rtol 1e-8\n"};
    const char *const sides[] = {"outside", "outside"};
    PetscReal        *flux[2] = {NULL, NULL}, largest_difference = 0.0;
    PetscInt          local_size = 0;

    PetscFunctionBeginUser;
    for (int solver = 0; solver < 2; ++solver) {
        ImmersedSurface    spheres[2];
        BodyFixture        f;
        char               options[1024];
        const PetscScalar *values;
        const PetscReal ***cell_type;
        const Cmpnts    ***residual;
        PetscInt           lo[3], hi[3];

        PetscCall(NearSpheres(spheres));
        PetscCall(PetscSNPrintf(options, sizeof(options), "-im 13\n-jm 13\n-km 13\n-dt 0.02\n-ps_ksp_atol 1e-13\n-ps_ksp_rtol 1e-13\n-ps_ksp_max_it 200\n%s", solver_options[solver]));
        PetscCall(BuildBodyFixture(&f, NULL, options, 2, spheres, sides));
        PetscCall(SetupImmersedBodies(f.simCtx));
        PetscCall(InitializeEulerianState(f.simCtx));
        for (PetscInt step = 1; step <= 2; ++step) {
            f.simCtx->step = step;
            f.simCtx->ti += f.simCtx->dt;
            PetscCall(FlowSolver(f.simCtx));
            PetscCall(PicurvAssertRealNear(0.0, f.simCtx->MaxDiv, 1.0e-8, "divergence in every fluid cell"));
            PetscCall(UpdateSolverHistoryVectors(f.user, PETSC_FALSE));
        }
        if (!f.user->Rhs) PetscCall(VecDuplicate(f.user->Ucont, &f.user->Rhs));
        PetscCall(VecSet(f.user->Ucont_o, 7.0));
        PetscCall(ComputeTotalResidual(f.user));
        GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
        PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
        PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->Rhs, (void *)&residual));
        for (PetscInt k = lo[2]; k < hi[2]; ++k)
            for (PetscInt j = lo[1]; j < hi[1]; ++j)
                for (PetscInt i = lo[0]; i < hi[0]; ++i)
                    if (!CellIsFluid(cell_type[k][j][i]) || !CellIsFluid(cell_type[k + 1][j][i]))
                        PetscCall(PicurvAssertRealNear(0.0, residual[k][j][i].z, 0.0, "the residual of a face the body sets"));
        PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->Rhs, (void *)&residual));
        PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));

        PetscCall(VecGetLocalSize(f.user->Ucont, &local_size));
        PetscCall(PetscMalloc1(local_size, &flux[solver]));
        PetscCall(VecGetArrayRead(f.user->Ucont, &values));
        PetscCall(PetscArraycpy(flux[solver], values, local_size));
        PetscCall(VecRestoreArrayRead(f.user->Ucont, &values));
        PetscCall(FlowSolver_Destroy(f.simCtx));
        PetscCall(DestroyBodyFixture(&f));
    }
    for (PetscInt n = 0; n < local_size; ++n) largest_difference = PetscMax(largest_difference, PetscAbsReal(flux[0][n] - flux[1][n]));
    PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, &largest_difference, 1, MPIU_REAL, MPI_MAX, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertRealNear(0.0, largest_difference, 1.0e-9, "Picard and Newton-Krylov fluxes"));
    PetscCall(PetscFree(flux[0]));
    PetscCall(PetscFree(flux[1]));
    PetscFunctionReturn(0);
}

/** @brief Total area of a surface's triangles. */
static PetscReal TriangleArea(const ImmersedSurface *surface)
{
    PetscReal area = 0.0;

    for (PetscInt t = 0; t < surface->num_triangles; ++t) {
        const Cmpnts    a = surface->vertices[surface->triangles[t][0]], b = surface->vertices[surface->triangles[t][1]], c = surface->vertices[surface->triangles[t][2]];
        const PetscReal x = (b.y - a.y) * (c.z - a.z) - (b.z - a.z) * (c.y - a.y);
        const PetscReal y = (b.z - a.z) * (c.x - a.x) - (b.x - a.x) * (c.z - a.z);
        const PetscReal z = (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
        area += 0.5 * PetscSqrtReal(x * x + y * y + z * z);
    }
    return area;
}

/** @brief Assert the three components of a vector. */
static PetscErrorCode AssertVector(Cmpnts expected, Cmpnts found, PetscReal tolerance, const char *context)
{
    PetscFunctionBeginUser;
    PetscCall(PicurvAssertRealNear(expected.x, found.x, tolerance, context));
    PetscCall(PicurvAssertRealNear(expected.y, found.y, tolerance, context));
    PetscCall(PicurvAssertRealNear(expected.z, found.z, tolerance, context));
    PetscFunctionReturn(0);
}

/** @brief Set `P` in the boundary cells to p(x) = level + gradient . x at their surface points. */
static PetscErrorCode SetSurfacePressure(UserCtx *user, PetscReal level, Cmpnts gradient)
{
    PetscReal ***pressure;

    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArray(user->da, user->P, &pressure));
    for (PetscInt n = 0; n < user->immersed_boundary_cell_count; ++n) {
        const struct ImmersedBoundaryCell *cell = &user->immersed_boundary_cells[n];
        const Cmpnts                       at = cell->surface_point;
        pressure[cell->k][cell->j][cell->i] = level + gradient.x * at.x + gradient.y * at.y + gradient.z * at.z;
    }
    PetscCall(DMDAVecRestoreArray(user->da, user->P, &pressure));
    PetscFunctionReturn(0);
}

/**
 * @brief On a sphere in a stretched grid the pieces add up to its triangles, a uniform pressure pushes
 *        nowhere, and a linear one pushes against its gradient by the gradient times the volume,
 *        through the centre.
 */
static PetscErrorCode TestPressureOnSphere(void)
{
    const char *const sides[] = {"outside"};
    const Cmpnts      centre = {0.52, 0.47, 0.5}, gradient = {2.0, -1.0, 0.5}, zero = {0.0, 0.0, 0.0};
    const PetscReal   radius = 0.26, volume = 4.0 / 3.0 * PETSC_PI * radius * radius * radius;
    const Cmpnts      force = {-volume * 2.0, volume * 1.0, -volume * 0.5};
    ImmersedSurface   sphere;
    BodyFixture       f;
    PetscReal         area;

    PetscFunctionBeginUser;
    PetscCall(SphereSurface(&sphere, centre, radius));
    area = TriangleArea(&sphere);
    PetscCall(BuildBodyFixture(&f, NULL, "-im 25\n-jm 25\n-km 25\n-rxs 1.02\n-rzs 0.98\n", 1, &sphere, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(VecSet(f.user->Ucat, 0.0));
    PetscCall(PicurvAssertRealNear(area, f.simCtx->immersedBodies[0].wetted_area, 1.0e-12, "wetted area of a sphere in the fluid"));
    PetscCall(SetSurfacePressure(f.user, 5.0, zero));
    PetscCall(ComputeImmersedBodyForces(f.user));
    PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].surface_pressure_force, 1.0e-12, "force of a uniform pressure"));
    PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].surface_torque, 1.0e-12, "torque of a uniform pressure"));
    PetscCall(SetSurfacePressure(f.user, 5.0, gradient));
    PetscCall(ComputeImmersedBodyForces(f.user));
    PetscCall(AssertVector(force, f.simCtx->immersedBodies[0].surface_pressure_force, 0.03 * 2.0 * volume, "force of a linear pressure"));
    PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].surface_friction_force, 0.0, "no friction in fluid at rest"));
    PetscCall(AssertVector(Point(centre.y * force.z - centre.z * force.y, centre.z * force.x - centre.x * force.z, centre.x * force.y - centre.y * force.x),
                           f.simCtx->immersedBodies[0].surface_torque, 0.03 * 2.0 * volume, "torque about the origin"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/**
 * @brief On an oblique wall that crosses the domain, only the part inside counts, and its pressure and
 *        friction are exact; the record holds them in physical units.
 */
static PetscErrorCode TestForceOnObliqueWall(void)
{
    const char *const sides[] = {"outside"};
    const PetscReal   cosine = PetscCosReal(PETSC_PI / 6.0), sine = PetscSinReal(PETSC_PI / 6.0);
    const PetscReal   area = 0.45 / (cosine * sine), pressure = 2.0, viscosity = 1.0 / 40.0;
    const Cmpnts      zero = {0.0, 0.0, 0.0};
    Cmpnts            before_flow_into_wall;
    ImmersedSurface   wall;
    BodyFixture       f;

    PetscFunctionBeginUser;
    PetscCall(ObliqueWallSurface(&wall));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 13\n-jm 13\n-km 9\n-ren 40\n", 1, &wall, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(PicurvAssertRealNear(area, f.simCtx->immersedBodies[0].wetted_area, 1.0e-12, "area of the wall inside the domain"));
    PetscCall(SetFluxesFromVelocity(f.user, ObliqueShear));
    PetscCall(ZeroImmersedBodyVelocity(f.user, f.user->Ucont, f.user->Ucat));
    PetscCall(UpdateLocalGhosts(f.user, FIELD_ID_UCONT));
    PetscCall(Contra2Cart(f.user));
    for (int call = 0; call < 13; ++call) PetscCall(ReconstructImmersedVelocity(f.user, PETSC_TRUE));
    PetscCall(SetSurfacePressure(f.user, pressure, zero));
    f.simCtx->scaling.L_ref = 2.0;
    f.simCtx->scaling.P_ref = 3.0;
    PetscCall(LogImmersedBodyDiagnostics(f.user));
    before_flow_into_wall = f.simCtx->immersedBodies[0].surface_friction_force;
    PetscCall(AssertVector(Point(-pressure * area * cosine, -pressure * area * sine, 0.0), f.simCtx->immersedBodies[0].surface_pressure_force, 1.0e-11, "pressure on the wall"));
    PetscCall(AssertVector(Point(-viscosity * area * sine, viscosity * area * cosine, viscosity * area * 0.7), f.simCtx->immersedBodies[0].surface_friction_force, 1.0e-11, "friction on the wall"));
    {
        /* Flow into the wall, which only an unconverged field has, is no friction. */
        const Cmpnts before = f.simCtx->immersedBodies[0].surface_friction_force;
        Cmpnts    ***ucat;
        PetscCall(DMDAVecGetArray(f.user->fda, f.user->Ucat, &ucat));
        for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
            const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
            ucat[cell->k][cell->j][cell->i].x += 6.0 * cell->wall_distance * cell->normal.x;
            ucat[cell->k][cell->j][cell->i].y += 6.0 * cell->wall_distance * cell->normal.y;
        }
        PetscCall(DMDAVecRestoreArray(f.user->fda, f.user->Ucat, &ucat));
        PetscCall(ComputeImmersedBodyForces(f.user));
        PetscCall(AssertVector(before, f.simCtx->immersedBodies[0].surface_friction_force, 1.0e-11, "flow into the wall adds no friction"));
    }
    if (f.simCtx->rank == 0) {
        const struct ImmersedBody *body = &f.simCtx->immersedBodies[0];
        const Cmpnts vectors[7] = {body->pressure_force, body->viscous_force, body->torque, body->momentum_inflow,
                                   body->surface_pressure_force, before_flow_into_wall, body->surface_torque};
        char   path[PETSC_MAX_PATH_LEN], line[4096] = "", *cursor = line;
        double column[25];
        FILE  *file;
        PetscCall(PetscSNPrintf(path, sizeof(path), "%s/immersed_bodies.csv", f.simCtx->analysis_dir));
        file = fopen(path, "r");
        PetscCheck(file, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Cannot read %s.", path);
        while (fgets(line, sizeof(line), file)) { }
        fclose(file);
        for (int skipped = 0; skipped < 3; ++skipped) cursor = strchr(cursor, ',') + 1;
        for (int n = 0; n < 25; ++n) {
            PetscCheck(cursor, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "The record ends after %d values.", n);
            column[n] = strtod(cursor, &cursor);
            cursor = (*cursor == ',') ? cursor + 1 : NULL;
        }
        PetscCall(PicurvAssertBool((PetscBool)(cursor == NULL), "no more columns"));
        PetscCall(PicurvAssertRealNear(4.0 * area, column[15], 1.0e-9, "recorded wetted area [m^2]"));
        PetscCall(PicurvAssertRealNear(-12.0 * pressure * area * cosine, column[16], 1.0e-8, "recorded pressure on the surface [N]"));
        for (int entry = 0; entry < 7; ++entry) {
            const PetscReal scale = (entry == 2 || entry == 6) ? 24.0 : 12.0;
            const double   *found = &column[3 + 3 * entry + (entry > 3)];
            PetscCall(AssertVector(Point(scale * vectors[entry].x, scale * vectors[entry].y, scale * vectors[entry].z),
                                   Point(found[0], found[1], found[2]), 1.0e-7, "recorded force or torque in physical units"));
        }
    }
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/**
 * @brief In a cylinder across a periodic span: fluid turning with it exerts no friction, and fluid that
 *        lags it by a constant shear exerts the shear times the area at the radius.
 */
static PetscErrorCode TestTorqueOnTurningCylinder(void)
{
    static const char *const options =
        "-im 17\n-jm 17\n-km 9\n-ren 50\n-immersed_body_0_surface_velocity_frame cartesian\n"
        "-immersed_body_0_surface_velocity_expr_0 \"-3*(y - 0.52)\"\n"
        "-immersed_body_0_surface_velocity_expr_1 \"3*(x - 0.5)\"\n-immersed_body_0_surface_velocity_expr_2 0\n";
    const char *const sides[] = {"inside"};
    const PetscReal   radius = 0.4, span = 1.0, area = 128.0 * 2.0 * radius * PetscSinReal(PETSC_PI / 128.0) * span;
    const Cmpnts      zero = {0.0, 0.0, 0.0};
    ImmersedSurface   cylinder;
    BodyFixture       f;
    Cmpnts         ***ucat;

    PetscFunctionBeginUser;
    PetscCall(CylinderSurface(&cylinder, Point(0.5, 0.52, 0.5), radius, -0.9, 0.9));
    PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, options, 1, &cylinder, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(PicurvAssertRealNear(area, f.simCtx->immersedBodies[0].wetted_area, 1.0e-12, "area of one periodic span"));
    PetscCall(SetFluxesFromVelocity(f.user, Turning));
    PetscCall(SynchronizePeriodicStaggeredFields(f.user, 1, (const FieldId[]){FIELD_ID_UCONT}));
    PetscCall(Contra2Cart(f.user));
    PetscCall(ReconstructImmersedVelocity(f.user, PETSC_FALSE));
    PetscCall(VecSet(f.user->P, 7.0));
    for (int lagging = 0; lagging < 2; ++lagging) {
        const PetscReal shear = lagging ? -5.0 : 0.0;
        PetscCall(DMDAVecGetArray(f.user->fda, f.user->Ucat, &ucat));
        for (PetscInt n = 0; n < f.user->immersed_boundary_cell_count; ++n) {
            const struct ImmersedBoundaryCell *cell = &f.user->immersed_boundary_cells[n];
            const Cmpnts                       turning = Turning(UniformCentre(f.user, cell->i, cell->j, cell->k));
            /* The way round is z x (outward radius), and the normal into the fluid points inward. */
            ucat[cell->k][cell->j][cell->i] = Point(turning.x + shear * cell->wall_distance * cell->normal.y,
                                                    turning.y - shear * cell->wall_distance * cell->normal.x, 0.0);
        }
        PetscCall(DMDAVecRestoreArray(f.user->fda, f.user->Ucat, &ucat));
        PetscCall(ComputeImmersedBodyForces(f.user));
        PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].surface_pressure_force, 1.0e-12, "uniform pressure on a closed ring"));
        PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].surface_friction_force, lagging ? 0.02 * area * 5.0 / 50.0 : 1.0e-11, "friction on the turning cylinder"));
        {
            const struct ImmersedBody *body = &f.simCtx->immersedBodies[0];
            const PetscReal about_axis = body->surface_torque.z - (0.5 * body->surface_friction_force.y - 0.52 * body->surface_friction_force.x);
            PetscCall(PicurvAssertRealNear(shear / 50.0 * area * radius, about_axis, lagging ? 0.01 * area * radius * 5.0 / 50.0 : 1.0e-11, "torque about the axis"));
        }
    }
    PetscCall(SetSurfacePressure(f.user, 7.0, Point(2.0, 0.0, 0.0)));
    PetscCall(ComputeImmersedBodyForces(f.user));
    PetscCall(AssertVector(Point(2.0 * PETSC_PI * radius * radius * span, 0.0, 0.0), f.simCtx->immersedBodies[0].surface_pressure_force,
                           0.03 * 2.0 * PETSC_PI * radius * radius, "pressure pushes a container outward"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief A field given at a point: the velocity and the pressure. */
typedef struct LinearFlow {
    Cmpnts    velocity, gradient[3]; /**< At the origin, and the gradient of its x, y and z component. */
    PetscReal pressure;              /**< At the origin. */
    Cmpnts    pressure_gradient;
} LinearFlow;

/**
 * @brief Set the flow in every cell that is not solid, a wrong pressure in the boundary cells and a wrong
 *        velocity in the solid ones, neither of which the force through the faces may use.
 */
static PetscErrorCode SetLinearFlow(UserCtx *user, const LinearFlow *flow)
{
    const Cmpnts    ***cent;
    const PetscReal ***cell_type;
    PetscReal       ***pressure;
    Cmpnts          ***ucat;
    PetscInt           lo[3], hi[3];

    PetscFunctionBeginUser;
    GetOwnedInteriorCellBounds(&user->info, lo, hi);
    PetscCall(VecSet(user->Ucat, 1.0e3)); /* The layers beyond the domain too. */
    PetscCall(VecSet(user->P, 1.0e3));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lCent, (void *)&cent));
    PetscCall(DMDAVecGetArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecGetArray(user->da, user->P, &pressure));
    for (PetscInt k = lo[2]; k < hi[2]; ++k)
        for (PetscInt j = lo[1]; j < hi[1]; ++j)
            for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                const Cmpnts at = cent[k][j][i], *g = flow->gradient, q = flow->pressure_gradient;
                if (CellIsFluid(cell_type[k][j][i])) pressure[k][j][i] = flow->pressure + q.x * at.x + q.y * at.y + q.z * at.z;
                if (CellIsSolid(cell_type[k][j][i])) continue;
                ucat[k][j][i] = Point(flow->velocity.x + g[0].x * at.x + g[0].y * at.y + g[0].z * at.z,
                                      flow->velocity.y + g[1].x * at.x + g[1].y * at.y + g[1].z * at.z,
                                      flow->velocity.z + g[2].x * at.x + g[2].y * at.y + g[2].z * at.z);
            }
    PetscCall(DMDAVecRestoreArray(user->da, user->P, &pressure));
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->lCellType, (void *)&cell_type));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lCent, (void *)&cent));
    {
        const FieldId cell_fields[] = {FIELD_ID_UCAT, FIELD_ID_P};
        PetscCall(SynchronizePeriodicCellFields(user, 2, cell_fields));
    }
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCAT));
    PetscCall(UpdateLocalGhosts(user, FIELD_ID_P));
    PetscFunctionReturn(0);
}

/** @brief The cross product of two vectors. */
static Cmpnts Cross(Cmpnts a, Cmpnts b)
{
    return Point(a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x);
}

/** @brief A uniform velocity. */
static Cmpnts UniformStream(Cmpnts point)
{
    (void)point;
    return Point(0.3, -0.7, 1.1);
}

/**
 * @brief A slab against each of the six domain faces in turn, on a grid stretched towards it: the force,
 *        torque and momentum through its unit area are exact for a linear velocity, a pressure that
 *        varies away from the slab, and a uniform stream.
 */
static PetscErrorCode TestForceThroughFacesOfSlab(void)
{
    static const char *const options[3] = {"-im 13\n-jm 11\n-km 9\n-ren 40\n-rxs 1.1\n", "-im 13\n-jm 11\n-km 9\n-ren 40\n-rys 1.1\n",
                                           "-im 13\n-jm 11\n-km 9\n-ren 40\n-rzs 1.1\n"};
    const char *const sides[] = {"outside"};
    const PetscReal   viscosity = 1.0 / 40.0;
    const Cmpnts      zero = {0.0, 0.0, 0.0};

    PetscFunctionBeginUser;
    for (int face = 0; face < 6; ++face) {
        const int          axis = face / 2, high = face % 2;
        const PetscReal    outward = high ? -1.0 : 1.0; /* The slab's normal into the fluid, along the axis. */
        const Cmpnts       normal = Point((axis == 0) * outward, (axis == 1) * outward, (axis == 2) * outward);
        const LinearFlow   flow = {{0.2, 0.1, -0.3}, {{1.0, 2.0, 3.0}, {-4.0, 5.0, 6.0}, {7.0, -8.0, 9.0}}, 2.0,
                                   {3.0 * (axis == 0), 3.0 * (axis == 1), 3.0 * (axis == 2)}};
        const Cmpnts      *g = flow.gradient;
        const PetscReal    low_edge = -4.0, high_edge = 5.0;
        const PetscReal ***cell_type;
        const Cmpnts    ***cent, ***cent_face;
        ImmersedSurface    slab;
        BodyFixture        f;
        Cmpnts             force, stress, at = {0.5, 0.5, 0.5};
        PetscReal          first_fluid[2] = {PETSC_MAX_REAL, PETSC_MAX_REAL}; /* Outward place of the fluid's first centre and of its face. */
        PetscInt           lo[3], hi[3];

        PetscCall(BoxSurface(&slab, Point(axis == 0 && high ? 0.68 : low_edge, axis == 1 && high ? 0.68 : low_edge, axis == 2 && high ? 0.68 : low_edge),
                             Point(axis == 0 && !high ? 0.32 : high_edge, axis == 1 && !high ? 0.32 : high_edge, axis == 2 && !high ? 0.32 : high_edge)));
        PetscCall(BuildBodyFixture(&f, NULL, options[axis], 1, &slab, sides));
        PetscCall(SetupImmersedBodies(f.simCtx));
        GetOwnedInteriorCellBounds(&f.user->info, lo, hi);
        PetscCall(DMDAVecGetArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
        PetscCall(DMDAVecGetArrayRead(f.user->fda, f.user->lCent, (void *)&cent));
        PetscCall(DMDAVecGetArrayRead(f.user->fda, axis == 0 ? f.user->lCentx : (axis == 1 ? f.user->lCenty : f.user->lCentz), (void *)&cent_face));
        for (PetscInt k = lo[2]; k < hi[2]; ++k)
            for (PetscInt j = lo[1]; j < hi[1]; ++j)
                for (PetscInt i = lo[0]; i < hi[0]; ++i) {
                    const Cmpnts centre = cent[k][j][i];
                    const Cmpnts wall_side = high ? cent_face[k][j][i] : cent_face[k - (axis == 2)][j - (axis == 1)][i - (axis == 0)];
                    if (!CellIsFluid(cell_type[k][j][i])) continue;
                    first_fluid[0] = PetscMin(first_fluid[0], centre.x * normal.x + centre.y * normal.y + centre.z * normal.z);
                    first_fluid[1] = PetscMin(first_fluid[1], wall_side.x * normal.x + wall_side.y * normal.y + wall_side.z * normal.z);
                }
        PetscCall(DMDAVecRestoreArrayRead(f.user->fda, axis == 0 ? f.user->lCentx : (axis == 1 ? f.user->lCenty : f.user->lCentz), (void *)&cent_face));
        PetscCall(DMDAVecRestoreArrayRead(f.user->fda, f.user->lCent, (void *)&cent));
        PetscCall(DMDAVecRestoreArrayRead(f.user->da, f.user->lCellType, (void *)&cell_type));
        PetscCallMPI(MPI_Allreduce(MPI_IN_PLACE, first_fluid, 2, MPIU_REAL, MPI_MIN, PETSC_COMM_WORLD));

        PetscCall(SetLinearFlow(f.user, &flow));
        PetscCall(VecSet(f.user->lUcont, 0.0));
        PetscCall(ComputeImmersedBodyForces(f.user));
        force = Point(-(2.0 + 3.0 * first_fluid[0] * outward) * normal.x, -(2.0 + 3.0 * first_fluid[0] * outward) * normal.y, -(2.0 + 3.0 * first_fluid[0] * outward) * normal.z);
        stress = Point(viscosity * (2.0 * g[0].x * normal.x + (g[0].y + g[1].x) * normal.y + (g[0].z + g[2].x) * normal.z),
                       viscosity * ((g[0].y + g[1].x) * normal.x + 2.0 * g[1].y * normal.y + (g[1].z + g[2].y) * normal.z),
                       viscosity * ((g[0].z + g[2].x) * normal.x + (g[1].z + g[2].y) * normal.y + 2.0 * g[2].z * normal.z));
        if (axis == 0) at.x = first_fluid[1] * outward;
        if (axis == 1) at.y = first_fluid[1] * outward;
        if (axis == 2) at.z = first_fluid[1] * outward;
        PetscCall(AssertVector(force, f.simCtx->immersedBodies[0].pressure_force, 1.0e-11, "pressure through the faces of a slab"));
        PetscCall(AssertVector(stress, f.simCtx->immersedBodies[0].viscous_force, 1.0e-11, "viscous force through the faces of a slab"));
        PetscCall(AssertVector(Cross(at, Point(force.x + stress.x, force.y + stress.y, force.z + stress.z)), f.simCtx->immersedBodies[0].torque, 1.0e-11,
                               "torque through the faces of a slab"));
        PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].momentum_inflow, 0.0, "no momentum without a flux"));
        {
            const Cmpnts     stream = UniformStream(zero);
            const LinearFlow uniform = {stream, {zero, zero, zero}, 0.0, zero};
            const PetscReal  into_body = -(stream.x * normal.x + stream.y * normal.y + stream.z * normal.z);
            PetscCall(SetLinearFlow(f.user, &uniform));
            PetscCall(SetFluxesFromVelocity(f.user, UniformStream));
            PetscCall(ComputeImmersedBodyForces(f.user));
            PetscCall(AssertVector(Point(into_body * stream.x, into_body * stream.y, into_body * stream.z), f.simCtx->immersedBodies[0].momentum_inflow, 1.0e-12,
                                   "momentum a stream carries into a slab"));
            PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].viscous_force, 1.0e-12, "no viscous force in a uniform stream"));
        }
        PetscCall(DestroyBodyFixture(&f));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Around a block in the middle of the grid, the stepped faces close: a linear pressure
 *        pushes by its gradient times the blocked volume and half a cell more on every face, a uniform
 *        stress not at all.
 */
static PetscErrorCode TestForceThroughFacesOfBlock(void)
{
    const char *const sides[] = {"outside"};
    const LinearFlow  flow = {{0.2, 0.1, -0.3}, {{1.0, 2.0, 3.0}, {-4.0, 5.0, 6.0}, {7.0, -8.0, 9.0}}, 5.0, {2.0, -1.0, 0.5}};
    const Cmpnts      zero = {0.0, 0.0, 0.0};
    const PetscReal   spacing = 1.0 / 16.0;
    ImmersedSurface   block;
    BodyFixture       f;
    PetscReal         volume;
    Cmpnts            force;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&block, Point(0.33, 0.33, 0.33), Point(0.67, 0.67, 0.67)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 17\n-jm 17\n-km 17\n-ren 40\n", 1, &block, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(SetLinearFlow(f.user, &flow));
    PetscCall(ComputeImmersedBodyForces(f.user));
    volume = (f.simCtx->immersedBodies[0].solid_cells + f.simCtx->immersedBodies[0].boundary_cells) * spacing * spacing * spacing +
             0.5 * spacing * f.simCtx->immersedBodies[0].flux_area / 3.0;
    force = Point(-2.0 * volume, 1.0 * volume, -0.5 * volume);
    PetscCall(AssertVector(force, f.simCtx->immersedBodies[0].pressure_force, 1.0e-12, "a linear pressure around a closed body"));
    PetscCall(AssertVector(zero, f.simCtx->immersedBodies[0].viscous_force, 1.0e-12, "a uniform stress around a closed body"));
    PetscCall(AssertVector(Cross(Point(0.5, 0.5, 0.5), force), f.simCtx->immersedBodies[0].torque, 1.0e-12, "its torque passes through the centre"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/**
 * @brief Two cylinders across a periodic span, one in the other: each body gets its own force, and
 *        the span's seam adds none.
 */
static PetscErrorCode TestForceThroughFacesAcrossPeriodicSpan(void)
{
    const char *const sides[] = {"inside", "outside"};
    const LinearFlow  flow = {{0.2, 0.1, -0.3}, {{1.0, 2.0, 0.0}, {-4.0, 5.0, 0.0}, {0.0, 0.0, 0.0}}, 5.0, {2.0, -1.0, 0.0}};
    const Cmpnts      zero = {0.0, 0.0, 0.0};
    const PetscReal   radius[2] = {0.42, 0.13};
    ImmersedSurface   cylinders[2];
    BodyFixture       f;

    PetscFunctionBeginUser;
    for (int n = 0; n < 2; ++n) PetscCall(CylinderSurface(&cylinders[n], Point(0.5, 0.5, 0.5), radius[n], -0.9, 0.9));
    PetscCall(BuildBodyFixture(&f, PERIODIC_SPAN_BCS, "-im 33\n-jm 33\n-km 9\n-ren 40\n", 2, cylinders, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(SetLinearFlow(f.user, &flow));
    PetscCall(ComputeImmersedBodyForces(f.user));
    for (int n = 0; n < 2; ++n) {
        const struct ImmersedBody *body = &f.simCtx->immersedBodies[n];
        const Cmpnts               force = body->pressure_force;
        /* Its cells, and for the container the region they leave; the pressure is read half a cell into the fluid. */
        const PetscReal            blocked = (body->solid_cells + body->boundary_cells) / (32.0 * 32.0 * 8.0);
        const PetscReal            push = (n == 0 ? 1.0 - blocked : -blocked) - 0.5 / 32.0 * body->flux_area / 2.0;

        PetscCall(AssertVector(zero, body->viscous_force, 1.0e-11, "a uniform stress on a closed ring"));
        PetscCall(PicurvAssertRealNear(2.0 * push, force.x, 1.0e-11, "the pressure pushes a rod back and its container on"));
        PetscCall(PicurvAssertRealNear(-0.5 * force.x, force.y, 1.0e-11, "along the pressure's gradient"));
        PetscCall(PicurvAssertRealNear(0.0, force.z, 1.0e-12, "and not along the span"));
        PetscCall(PicurvAssertRealNear(0.5 * (force.y - force.x), body->torque.z, 1.0e-11, "with a torque through the axis"));
        PetscCall(PicurvAssertRealNear(-0.5 * force.y, body->torque.x, 1.0e-11, "and through the middle of the span"));
    }
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/** @brief Of two boxes that overlap, neither counts the part of its surface inside the other. */
static PetscErrorCode TestOverlappingBodiesShareNoArea(void)
{
    const char *const sides[] = {"outside", "outside"};
    ImmersedSurface   boxes[2];
    BodyFixture       f;

    PetscFunctionBeginUser;
    PetscCall(BoxSurface(&boxes[0], Point(0.2, 0.2, 0.2), Point(0.8, 0.8, 0.5)));
    PetscCall(BoxSurface(&boxes[1], Point(0.35, 0.35, 0.3), Point(0.65, 0.65, 0.8)));
    PetscCall(BuildBodyFixture(&f, NULL, "-im 33\n-jm 33\n-km 33\n", 2, boxes, sides));
    PetscCall(SetupImmersedBodies(f.simCtx));
    PetscCall(PicurvAssertRealNear(2.0 * 0.36 + 4.0 * 0.18 - 0.09, f.simCtx->immersedBodies[0].wetted_area, 0.03, "the lower box without the post's foot"));
    PetscCall(PicurvAssertRealNear(4.0 * 0.09 + 0.09, f.simCtx->immersedBodies[1].wetted_area, 0.03, "the post above the lower box"));
    PetscCall(DestroyBodyFixture(&f));
    PetscFunctionReturn(0);
}

/**
 * @brief Entry point for the immersed-boundary suite.
 */
int main(int argc, char **argv)
{
    PetscErrorCode ierr;
    const PicurvTestCase cases[] = {
        {"nearest-point-of-box", TestNearestPointOfBox},
        {"side-near-reentrant-edge", TestSideNearReentrantEdge},
        {"side-near-acute-edge-and-tip", TestSideNearAcuteEdgeAndTip},
        {"open-or-miswound-surface-is-refused", TestOpenOrMiswoundSurfaceIsRefused},
        {"sphere-in-box", TestSphereInBox},
        {"pipe-around-rod-across-periodic-span", TestPipeAroundRodAcrossPeriodicSpan},
        {"block-against-domain-faces", TestBlockAgainstDomainFaces},
        {"donors-across-periodic-seam", TestDonorsAcrossPeriodicSeam},
        {"pocket-in-block", TestPocketInBlock},
        {"narrow-gap-between-bodies", TestNarrowGapBetweenBodies},
        {"wall-through-cell-centres", TestWallThroughCellCentres},
        {"initial-velocity-stays-out-of-the-body", TestInitialVelocityStaysOutOfTheBody},
        {"shear-beside-oblique-wall", TestShearBesideObliqueWall},
        {"flow-onto-wall", TestFlowOntoWall},
        {"turning-with-the-cylinder", TestTurningWithTheCylinder},
        {"velocity-depends-on-fluxes-alone", TestVelocityDependsOnFluxesAlone},
        {"body-fluxes-are-balanced", TestBodyFluxesAreBalanced},
        {"flow-solvers-agree-around-spheres", TestFlowSolversAgreeAroundSpheres},
        {"pressure-on-sphere", TestPressureOnSphere},
        {"force-on-oblique-wall", TestForceOnObliqueWall},
        {"torque-on-turning-cylinder", TestTorqueOnTurningCylinder},
        {"force-through-faces-of-slab", TestForceThroughFacesOfSlab},
        {"force-through-faces-of-block", TestForceThroughFacesOfBlock},
        {"force-through-faces-across-periodic-span", TestForceThroughFacesAcrossPeriodicSpan},
        {"overlapping-bodies-share-no-area", TestOverlappingBodiesShareNoArea},
        {"separated-fluid-is-refused", TestSeparatedFluidIsRefused},
    };

    ierr = PetscInitialize(&argc, &argv, NULL, "PICurv immersed-boundary tests");
    if (ierr) return (int)ierr;
    ierr = PicurvRunTests("unit-immersed-boundary", cases, sizeof(cases) / sizeof(cases[0]));
    if (ierr) { PetscFinalize(); return (int)ierr; }
    ierr = PetscFinalize();
    return (int)ierr;
}

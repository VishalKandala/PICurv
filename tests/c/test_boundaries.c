/**
 * @file test_boundaries.c
 * @brief C unit tests for boundary factories, inlet ownership, and face helpers.
 */

#include "test_support.h"
#include <sys/stat.h>

#include "Boundaries.h"
#include "wallfunction.h"

/**
 * @brief Appends one key/value pair to a linked list of boundary-condition parameters.
 */
static PetscErrorCode AppendBCParam(BC_Param **head, const char *key, const char *value)
{
    BC_Param *node = NULL;
    BC_Param **cursor = head;

    PetscFunctionBeginUser;
    PetscCheck(head != NULL, PETSC_COMM_SELF, PETSC_ERR_ARG_NULL, "BC param list head cannot be NULL.");
    PetscCall(PetscCalloc1(1, &node));
    PetscCall(PetscStrallocpy(key, &node->key));
    PetscCall(PetscStrallocpy(value, &node->value));
    while (*cursor) {
        cursor = &(*cursor)->next;
    }
    *cursor = node;
    PetscFunctionReturn(0);
}
/**
 * @brief Destroys one boundary-condition handler allocated by a boundary test.
 */

static PetscErrorCode DestroyBoundaryHandler(BoundaryCondition **bc_ptr)
{
    BoundaryCondition *bc = NULL;
    PetscFunctionBeginUser;
    if (!bc_ptr || !*bc_ptr) PetscFunctionReturn(0);

    bc = *bc_ptr;
    if (bc->Destroy) {
        PetscCall(bc->Destroy(bc));
    }
    PetscCall(PetscFree(bc));
    *bc_ptr = NULL;
    PetscFunctionReturn(0);
}

/**
 * @brief Chooses a stable interior node index for face-sample assertions on tiny test grids.
 */
static PetscInt InteriorSampleIndex(PetscInt nodes)
{
    PetscInt index = 3;

    if (index >= nodes - 1) {
        index = nodes - 2;
    }
    if (index < 1) {
        index = 1;
    }
    return index;
}

/**
 * @brief Extracts the velocity component aligned with the supplied boundary-face normal.
 */
static PetscReal GetFaceNormalComponent(Cmpnts value, BCFace face)
{
    switch (face) {
        case BC_FACE_NEG_X:
        case BC_FACE_POS_X:
            return value.x;
        case BC_FACE_NEG_Y:
        case BC_FACE_POS_Y:
            return value.y;
        case BC_FACE_NEG_Z:
        case BC_FACE_POS_Z:
            return value.z;
    }
    return 0.0;
}

/**
 * @brief Returns the sign convention used for face-normal flux expectations.
 */
static PetscReal GetFaceOrientationSign(BCFace face)
{
    switch (face) {
        case BC_FACE_NEG_X:
        case BC_FACE_NEG_Y:
        case BC_FACE_NEG_Z:
            return 1.0;
        case BC_FACE_POS_X:
        case BC_FACE_POS_Y:
        case BC_FACE_POS_Z:
            return -1.0;
    }
    return 0.0;
}

/**
 * @brief Configures @p face as a prescribed-velocity inlet with source 0 in the normal frame.
 * @details The source's options live in the global database, so each call replaces the last.
 */
static PetscErrorCode ConfigureNormalSourceInlet(UserCtx *user, BCFace face, const char *speed)
{
    PetscFunctionBeginUser;
    user->boundary_faces[face].face_id = face;
    user->boundary_faces[face].mathematical_type = INLET;
    user->boundary_faces[face].handler_type = BC_HANDLER_INLET_PRESCRIBED_VELOCITY;
    PetscCall(AppendBCParam(&user->boundary_faces[face].params, "source_id", "0"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_frame", "normal"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_0", speed));
    PetscFunctionReturn(0);
}

/**
 * @brief Computes the number of face-interior sample points for a given boundary face.
 */
static PetscReal GetFaceInteriorPointCount(const UserCtx *user, BCFace face)
{
    switch (face) {
        case BC_FACE_NEG_X:
        case BC_FACE_POS_X:
            return (PetscReal)(user->info.my - 2) * (PetscReal)(user->info.mz - 2);
        case BC_FACE_NEG_Y:
        case BC_FACE_POS_Y:
            return (PetscReal)(user->info.mx - 2) * (PetscReal)(user->info.mz - 2);
        case BC_FACE_NEG_Z:
        case BC_FACE_POS_Z:
            return (PetscReal)(user->info.mx - 2) * (PetscReal)(user->info.my - 2);
    }
    return 0.0;
}

/**
 * @brief Selects representative `Ucont` and `Ubcs` slots for face-matrix assertions.
 */
static PetscErrorCode GetRepresentativeFaceSlots(const UserCtx *user,
                                                 BCFace face,
                                                 PetscInt *ucont_k,
                                                 PetscInt *ucont_j,
                                                 PetscInt *ucont_i,
                                                 PetscInt *ubcs_k,
                                                 PetscInt *ubcs_j,
                                                 PetscInt *ubcs_i)
{
    const PetscInt sample_i = InteriorSampleIndex(user->info.mx);
    const PetscInt sample_j = InteriorSampleIndex(user->info.my);
    const PetscInt sample_k = InteriorSampleIndex(user->info.mz);

    PetscFunctionBeginUser;
    switch (face) {
        case BC_FACE_NEG_X:
            *ucont_k = sample_k; *ucont_j = sample_j; *ucont_i = 0;
            *ubcs_k = sample_k; *ubcs_j = sample_j; *ubcs_i = 0;
            break;
        case BC_FACE_POS_X:
            *ucont_k = sample_k; *ucont_j = sample_j; *ucont_i = user->info.mx - 2;
            *ubcs_k = sample_k; *ubcs_j = sample_j; *ubcs_i = user->info.mx - 1;
            break;
        case BC_FACE_NEG_Y:
            *ucont_k = sample_k; *ucont_j = 0; *ucont_i = sample_i;
            *ubcs_k = sample_k; *ubcs_j = 0; *ubcs_i = sample_i;
            break;
        case BC_FACE_POS_Y:
            *ucont_k = sample_k; *ucont_j = user->info.my - 2; *ucont_i = sample_i;
            *ubcs_k = sample_k; *ubcs_j = user->info.my - 1; *ubcs_i = sample_i;
            break;
        case BC_FACE_NEG_Z:
            *ucont_k = 0; *ucont_j = sample_j; *ucont_i = sample_i;
            *ubcs_k = 0; *ubcs_j = sample_j; *ubcs_i = sample_i;
            break;
        case BC_FACE_POS_Z:
            *ucont_k = user->info.mz - 2; *ucont_j = sample_j; *ucont_i = sample_i;
            *ubcs_k = user->info.mz - 1; *ubcs_j = sample_j; *ubcs_i = sample_i;
            break;
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Selects center, off-center, and wall-adjacent slots for parabolic-face checks.
 */
static PetscErrorCode GetParabolicSampleSlots(const UserCtx *user,
                                              BCFace face,
                                              PetscInt *center_k,
                                              PetscInt *center_j,
                                              PetscInt *center_i,
                                              PetscInt *off_k,
                                              PetscInt *off_j,
                                              PetscInt *off_i,
                                              PetscInt *wall_k,
                                              PetscInt *wall_j,
                                              PetscInt *wall_i,
                                              PetscInt *ubcs_center_k,
                                              PetscInt *ubcs_center_j,
                                              PetscInt *ubcs_center_i)
{
    PetscFunctionBeginUser;
    switch (face) {
        case BC_FACE_NEG_X:
            *center_k = 3; *center_j = 3; *center_i = 0;
            *off_k = 2; *off_j = 2; *off_i = 0;
            *wall_k = 1; *wall_j = 1; *wall_i = 0;
            *ubcs_center_k = 3; *ubcs_center_j = 3; *ubcs_center_i = 0;
            break;
        case BC_FACE_POS_X:
            *center_k = 3; *center_j = 3; *center_i = user->info.mx - 2;
            *off_k = 2; *off_j = 2; *off_i = user->info.mx - 2;
            *wall_k = 1; *wall_j = 1; *wall_i = user->info.mx - 2;
            *ubcs_center_k = 3; *ubcs_center_j = 3; *ubcs_center_i = user->info.mx - 1;
            break;
        case BC_FACE_NEG_Y:
            *center_k = 3; *center_j = 0; *center_i = 3;
            *off_k = 2; *off_j = 0; *off_i = 2;
            *wall_k = 1; *wall_j = 0; *wall_i = 1;
            *ubcs_center_k = 3; *ubcs_center_j = 0; *ubcs_center_i = 3;
            break;
        case BC_FACE_POS_Y:
            *center_k = 3; *center_j = user->info.my - 2; *center_i = 3;
            *off_k = 2; *off_j = user->info.my - 2; *off_i = 2;
            *wall_k = 1; *wall_j = user->info.my - 2; *wall_i = 1;
            *ubcs_center_k = 3; *ubcs_center_j = user->info.my - 1; *ubcs_center_i = 3;
            break;
        case BC_FACE_NEG_Z:
            *center_k = 0; *center_j = 3; *center_i = 3;
            *off_k = 0; *off_j = 2; *off_i = 2;
            *wall_k = 0; *wall_j = 1; *wall_i = 1;
            *ubcs_center_k = 0; *ubcs_center_j = 3; *ubcs_center_i = 3;
            break;
        case BC_FACE_POS_Z:
            *center_k = user->info.mz - 2; *center_j = 3; *center_i = 3;
            *off_k = user->info.mz - 2; *off_j = 2; *off_i = 2;
            *wall_k = user->info.mz - 2; *wall_j = 1; *wall_i = 1;
            *ubcs_center_k = user->info.mz - 1; *ubcs_center_j = 3; *ubcs_center_i = 3;
            break;
        default:
            SETERRQ(PETSC_COMM_SELF, PETSC_ERR_ARG_OUTOFRANGE, "Unknown boundary face %d.", (int)face);
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Resets one boundary-face configuration entry to a neutral test-local baseline.
 */
static void ResetBoundaryFaceConfig(BoundaryFaceConfig *cfg)
{
    cfg->mathematical_type = INTERFACE;
    cfg->handler_type = BC_HANDLER_UNDEFINED;
    cfg->face_id = BC_FACE_NEG_X;
    if (cfg->params) {
        FreeBC_ParamList(cfg->params);
        cfg->params = NULL;
    }
}
/**
 * @brief Tests that face-service detection matches a defined inlet face.
 */

static PetscErrorCode TestCanRankServiceFaceMatchesInletWhenDefined(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscBool generic_face = PETSC_FALSE;
    PetscBool any_face_serviceable = PETSC_FALSE;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));

    for (BCFace face = BC_FACE_NEG_X; face <= BC_FACE_POS_Z; face++) {
        PetscCall(CanRankServiceFace(&user->info, user->IM, user->JM, user->KM, face, &generic_face));
        if (generic_face) {
            any_face_serviceable = PETSC_TRUE;
        }

    }
    PetscCall(PicurvAssertBool(any_face_serviceable, "at least one global face should be serviceable in a non-degenerate domain"));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that every boundary-face element belongs to exactly one rank, one that owns its layer.
 *
 * @details Splits a 10 x 7 x 8-point grid by fabricating each rank's index block, so all six faces
 * are covered without MPI. The last rank along an axis holds the dummy point and the face's own
 * layer; when it holds only those two points it owns no cell's origin node, and a predicate that
 * counts origins gives the + face to the rank before it, which does not own the layer, and drops
 * the last row of the other four faces. The splits put that rank along each axis, along all three
 * at once, and nowhere (the control).
 */
static PetscErrorCode TestBoundaryFaceElementsPartitionEveryFace(void)
{
    enum { MAX_SPLIT = 4 };
    static const PetscInt m[3] = {10, 7, 8};
    static const PetscInt widths[5][3][MAX_SPLIT] = {
        {{3, 3, 2, 2}, {7}, {8}},
        {{10}, {3, 2, 2}, {8}},
        {{10}, {7}, {3, 3, 2}},
        {{2, 6, 2}, {5, 2}, {6, 2}},
        {{5, 5}, {4, 3}, {4, 4}}};

    PetscFunctionBeginUser;
    for (PetscInt split = 0; split < 5; ++split) {
        for (PetscInt face = 0; face < 6; ++face) {
            const PetscInt normal = face / 2, a = normal == 0 ? 1 : 0, b = normal == 2 ? 1 : 2;
            const PetscInt layer = (face % 2) ? m[normal] - 2 : 0;
            PetscInt       owners[10][10] = {{0}}, start[3];
            UserCtx       *user = NULL;
            PetscInt       r[3];

            PetscCall(PetscNew(&user));
            user->info.mx = m[0]; user->info.my = m[1]; user->info.mz = m[2];
            user->IM = m[0] - 1; user->JM = m[1] - 1; user->KM = m[2] - 1;
            start[2] = 0;
            for (r[2] = 0; r[2] < MAX_SPLIT && widths[split][2][r[2]] > 0; start[2] += widths[split][2][r[2]++]) {
                start[1] = 0;
                for (r[1] = 0; r[1] < MAX_SPLIT && widths[split][1][r[1]] > 0; start[1] += widths[split][1][r[1]++]) {
                    start[0] = 0;
                    for (r[0] = 0; r[0] < MAX_SPLIT && widths[split][0][r[0]] > 0; start[0] += widths[split][0][r[0]++]) {
                        BoundaryFaceElements e;

                        user->info.xs = start[0]; user->info.xm = widths[split][0][r[0]];
                        user->info.ys = start[1]; user->info.ym = widths[split][1][r[1]];
                        user->info.zs = start[2]; user->info.zm = widths[split][2][r[2]];
                        PetscCall(GetBoundaryFaceElements(user, (BCFace)face, &e));
                        if (e.n[0] * e.n[1] == 0) continue;
                        PetscCall(PicurvAssertIntEqual(layer, e.layer, "the face's layer"));
                        PetscCall(PicurvAssertBool((PetscBool)(layer >= start[normal] &&
                                                               layer < start[normal] + widths[split][normal][r[normal]]),
                                                   "a rank serves only a face whose layer it owns"));
                        for (PetscInt q = 0; q < e.n[1]; ++q)
                            for (PetscInt p = 0; p < e.n[0]; ++p) owners[e.lo[1] + q][e.lo[0] + p]++;
                    }
                }
            }
            for (PetscInt q = 0; q < m[b]; ++q)
                for (PetscInt p = 0; p < m[a]; ++p) {
                    const PetscInt interior = (p > 0 && p < m[a] - 1 && q > 0 && q < m[b] - 1) ? 1 : 0;
                    PetscCall(PicurvAssertIntEqual(interior, owners[q][p], "ranks serving one face element"));
                }
            PetscCall(PetscFree(user));
        }
    }
    PetscFunctionReturn(0);
}
/**
 * @brief Tests the boundary-condition factory assignments for representative handlers.
 */

static PetscErrorCode TestBoundaryConditionFactoryAssignments(void)
{
    BoundaryCondition *wall = NULL;
    BoundaryCondition *inlet = NULL;

    PetscFunctionBeginUser;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_NOSLIP, &wall));
    PetscCall(PicurvAssertBool((PetscBool)(wall != NULL), "factory should return wall handler"));
    PetscCall(PicurvAssertIntEqual(BC_PRIORITY_WALL, wall->priority, "wall handler priority"));
    PetscCall(PicurvAssertBool((PetscBool)(wall->Apply != NULL), "wall handler should expose Apply"));
    PetscCall(PicurvAssertBool((PetscBool)(wall->Destroy == NULL), "wall handler should not require destroy hook"));
    PetscCall(DestroyBoundaryHandler(&wall));

    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &inlet));
    PetscCall(PicurvAssertBool((PetscBool)(inlet != NULL), "factory should return inlet handler"));
    PetscCall(PicurvAssertIntEqual(BC_PRIORITY_INLET, inlet->priority, "inlet handler priority"));
    PetscCall(PicurvAssertBool((PetscBool)(inlet->Initialize != NULL), "inlet handler should expose Initialize"));
    PetscCall(PicurvAssertBool((PetscBool)(inlet->Apply != NULL), "inlet handler should expose Apply"));
    PetscCall(PicurvAssertBool((PetscBool)(inlet->Destroy != NULL), "inlet handler should expose its destroy hook"));
    PetscCall(DestroyBoundaryHandler(&inlet));

    PetscFunctionReturn(0);
}

/**
 * @brief Reapplies a static inlet through the first three time-step contexts.
 */
static PetscErrorCode ApplyInletAcrossFirstSteps(BoundaryCondition *bc, BCContext *ctx)
{
    PetscFunctionBeginUser;
    for (PetscInt step = 0; step < 3; step++) {
        PetscReal local_inflow = 0.0, local_outflow = 0.0;
        ctx->user->simCtx->step = step;
        ctx->user->simCtx->ti = 0.1 * (PetscReal)step;
        PetscCall(VecSet(ctx->user->Ucont, -91.0));
        PetscCall(VecSet(ctx->user->Bcs.Ubcs, -92.0));
        PetscCall(bc->PreStep(bc, ctx, &local_inflow, &local_outflow));
        PetscCall(bc->Apply(bc, ctx));
    }
    PetscFunctionReturn(0);
}
/**
 * @brief Tests the implemented-handler matrix exposed by the factory.
 */

static PetscErrorCode TestBoundaryConditionFactoryImplementedHandlerMatrix(void)
{
    struct HandlerExpectation {
        BCHandlerType handler;
        BCPriorityType priority;
        PetscBool expect_apply;
        PetscBool expect_initialize;
    };
    const struct HandlerExpectation expectations[] = {
        {BC_HANDLER_WALL_NOSLIP, BC_PRIORITY_WALL, PETSC_TRUE, PETSC_FALSE},
        {BC_HANDLER_WALL_FREE_SLIP, BC_PRIORITY_WALL, PETSC_TRUE, PETSC_FALSE},
        {BC_HANDLER_INLET_PRESCRIBED_VELOCITY, BC_PRIORITY_INLET, PETSC_TRUE, PETSC_TRUE},
        {BC_HANDLER_OUTLET_CONSERVATION, BC_PRIORITY_OUTLET, PETSC_TRUE, PETSC_FALSE},
    };

    PetscFunctionBeginUser;
    for (size_t i = 0; i < sizeof(expectations) / sizeof(expectations[0]); ++i) {
        BoundaryCondition *bc = NULL;
        PetscCall(BoundaryCondition_Create(expectations[i].handler, &bc));
        PetscCall(PicurvAssertBool((PetscBool)(bc != NULL), "factory should allocate a handler object"));
        PetscCall(PicurvAssertIntEqual(expectations[i].priority, bc->priority, "handler priority should match expectation"));
        PetscCall(PicurvAssertBool((PetscBool)((bc->Apply != NULL) == expectations[i].expect_apply), "Apply hook expectation mismatch"));
        PetscCall(PicurvAssertBool((PetscBool)((bc->Initialize != NULL) == expectations[i].expect_initialize), "Initialize hook expectation mismatch"));
        PetscCall(DestroyBoundaryHandler(&bc));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Writes a tiny canonical PICSLICE profile for boundary handler tests.
 */
static PetscErrorCode WritePicSliceForTests(const char *path, PetscInt n1, PetscInt n2, PetscReal base)
{
    FILE *fd = NULL;

    PetscFunctionBeginUser;
    fd = fopen(path, "w");
    PetscCheck(fd != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Could not open %s for writing.", path);
    PetscCheck(fprintf(fd, "PICSLICE\n1\n%d %d\n", (int)n1, (int)n2) >= 0,
               PETSC_COMM_SELF, PETSC_ERR_FILE_WRITE, "Could not write PICSLICE header.");
    for (PetscInt a = 0; a < n1; a++) {
        for (PetscInt b = 0; b < n2; b++) {
            PetscReal value = base + (PetscReal)(10 * a + b);
            PetscCheck(fprintf(fd, "%.16e\n", (double)value) >= 0,
                       PETSC_COMM_SELF, PETSC_ERR_FILE_WRITE, "Could not write PICSLICE value.");
        }
    }
    fclose(fd);
    PetscFunctionReturn(0);
}

/**
 * @brief Tests a prescribed-velocity inlet loading and applying one Z-face PICSLICE profile.
 */
static PetscErrorCode TestInletPicSliceSourceBehavior(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;
    char profile_path[PETSC_MAX_PATH_LEN];
    PetscReal local_inflow = 0.0;
    PetscReal local_outflow = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 5, 5));
    PetscCall(PicurvPopulateIdentityMetrics(user));

    PetscCall(PetscSNPrintf(profile_path, sizeof(profile_path), "/tmp/picurv_unit_profile_%d.picslice", (int)getpid()));
    PetscCall(WritePicSliceForTests(profile_path, user->JM - 1, user->IM - 1, 2.0));

    user->boundary_faces[BC_FACE_NEG_Z].face_id = BC_FACE_NEG_Z;
    user->boundary_faces[BC_FACE_NEG_Z].mathematical_type = INLET;
    user->boundary_faces[BC_FACE_NEG_Z].handler_type = BC_HANDLER_INLET_PRESCRIBED_VELOCITY;
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_id", "7"));
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_file", profile_path));

    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Bcs.Ubcs, 0.0));

    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertRealNear(2.0, ucont[0][1][1].z, 1.0e-12, "profile inlet should apply first scalar speed"));
    PetscCall(PicurvAssertRealNear(13.0, ucont[0][2][2].z, 1.0e-12, "profile inlet should preserve PICSLICE ordering"));
    PetscCall(PicurvAssertRealNear(24.0, ubcs[0][3][3].z, 1.0e-12, "profile inlet should write boundary velocity"));
    PetscCall(PicurvAssertRealNear(35.0, ucont[0][4][4].z, 1.0e-12, "profile inlet should consume the last face-cell slot"));
    PetscCall(PicurvAssertRealNear(35.0, ubcs[0][4][4].z, 1.0e-12, "profile inlet should write the last face-cell boundary value"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertBool((PetscBool)(local_inflow > 0.0), "profile inlet PostStep should accumulate positive negative-face flux"));
    PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "profile inlet should not add to outflow"));

    PetscCall(DestroyBoundaryHandler(&bc));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    remove(profile_path);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests expressions added to a profile file: a bulk velocity scales the expressions and
 *        leaves the file's data as measured, as it does a generator's field in the interior.
 */
static PetscErrorCode TestInletSourceAddsToPicSlice(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    char profile_path[PETSC_MAX_PATH_LEN];

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 5, 5));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(PetscSNPrintf(profile_path, sizeof(profile_path), "/tmp/picurv_unit_sum_%d.picslice", (int)getpid()));
    PetscCall(WritePicSliceForTests(profile_path, user->JM - 1, user->IM - 1, 2.0));
    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "1.0"));
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_file", profile_path));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(3.0, ucont[0][1][1].z, 1.0e-12, "the expression adds to the file's first speed"));
    PetscCall(PicurvAssertRealNear(36.0, ucont[0][4][4].z, 1.0e-12, "the expression adds to the file's last speed"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DestroyBoundaryHandler(&bc));

    /* A bulk of the file's mean plus 2 asks the expression, of value 1, for a factor of 2. */
    {
        PetscReal mean = 0.0;
        PetscInt  slots = 0;
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        for (PetscInt j = 1; j < user->JM; ++j) for (PetscInt i = 1; i < user->IM; ++i) { mean += ucont[0][j][i].z - 1.0; ++slots; }
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        mean /= (PetscReal)slots;
        char bulk[64];
        PetscCall(PetscSNPrintf(bulk, sizeof(bulk), "%.17g", (double)(mean + 2.0)));
        PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_bulk_velocity", bulk));
    }
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(4.0, ucont[0][1][1].z, 1.0e-10, "a bulk velocity scales the expression, not the file"));
    PetscCall(PicurvAssertRealNear(37.0, ucont[0][4][4].z, 1.0e-10, "the file's speeds keep their measured differences"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_bulk_velocity"));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_frame"));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_expr_0"));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    remove(profile_path);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that unsupported handler types are rejected by the factory.
 */

static PetscErrorCode TestBoundaryConditionFactoryRejectsUnsupportedHandler(void)
{
    BoundaryCondition *bc = NULL;
    PetscErrorCode ierr_create;

    PetscFunctionBeginUser;
    PetscCall(PetscPushErrorHandler(PetscIgnoreErrorHandler, NULL));
    ierr_create = BoundaryCondition_Create(BC_HANDLER_OUTLET_PRESSURE, &bc);
    PetscCall(PetscPopErrorHandler());

    PetscCall(PicurvAssertBool((PetscBool)(ierr_create != 0), "unsupported handler should return a non-zero error code"));
    if (bc) {
        PetscCall(PetscFree(bc));
    }
    PetscFunctionReturn(0);
}
/**
 * @brief Tests a constant normal-speed source's face writes and flux on a Z inlet.
 */

static PetscErrorCode TestInletNormalSourceBehavior(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;
    PetscReal local_inflow = 0.0;
    PetscReal local_outflow = 0.0;
    PetscReal expected_flux = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(VecSet(user->Ucont, 0.0));
    PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
    PetscCall(PicurvPopulateIdentityMetrics(user));

    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "2.5"));

    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertRealNear(2.5, ucont[0][3][3].z, 1.0e-12, "constant inlet should set Ucont normal component"));
    PetscCall(PicurvAssertRealNear(2.5, ubcs[0][3][3].z, 1.0e-12, "constant inlet should set Ubcs normal component"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));

    expected_flux = (PetscReal)(user->info.mx - 2) * (PetscReal)(user->info.my - 2) * 2.5;
    PetscCall(PicurvAssertRealNear(expected_flux, local_inflow, 1.0e-12, "constant inlet PostStep should sum the face flux"));
    PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "constant inlet should not contribute to outflow accumulation"));

    PetscCall(DestroyBoundaryHandler(&bc));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Verifies curvilinear projection and Cartesian dummy reflection for the shared inlet path.
 */
static PetscErrorCode TestInletCommonApplicationCurvilinearMetric(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***zet = NULL, ***ucont = NULL, ***ubcs = NULL, ***ucat = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(DMDAVecGetArray(user->fda, user->lZet, &zet));
    zet[0][3][3].x = 0.0;
    zet[0][3][3].y = 3.0;
    zet[0][3][3].z = 4.0;
    PetscCall(DMDAVecRestoreArray(user->fda, user->lZet, &zet));

    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "2.0"));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertRealNear(10.0, ucont[0][3][3].z, 1.0e-12,
                                   "Ucont should be the Cartesian inlet velocity dotted with the face metric"));
    PetscCall(PicurvAssertRealNear(0.0, ubcs[0][3][3].x, 1.0e-12,
                                   "curvilinear normal velocity should preserve its Cartesian x component"));
    PetscCall(PicurvAssertRealNear(1.2, ubcs[0][3][3].y, 1.0e-12,
                                   "curvilinear normal velocity should include Cartesian y"));
    PetscCall(PicurvAssertRealNear(1.6, ubcs[0][3][3].z, 1.0e-12,
                                   "curvilinear normal velocity should include Cartesian z"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));

    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(UpdateDummyCells(user, FIELD_ID_UCAT));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, &ucat));
    PetscCall(PicurvAssertRealNear(-1.0, ucat[0][3][3].x, 1.0e-12,
                                   "dummy reflection should act on Cartesian x"));
    PetscCall(PicurvAssertRealNear(1.4, ucat[0][3][3].y, 1.0e-12,
                                   "dummy reflection should act on Cartesian y"));
    PetscCall(PicurvAssertRealNear(2.2, ucat[0][3][3].z, 1.0e-12,
                                   "dummy reflection should act on Cartesian z"));
    PetscCall(PicurvAssertRealNear(1.0, ucat[1][3][3].y, 1.0e-12,
                                   "dummy reflection should not overwrite the adjacent interior value"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, &ucat));

    PetscCall(DestroyBoundaryHandler(&bc));
    ResetBoundaryFaceConfig(&user->boundary_faces[BC_FACE_NEG_Z]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests wall no-slip application across the full face matrix.
 */
static PetscErrorCode TestWallNoSlipHandlerFaceMatrix(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;
    const BCFace faces[] = {
        BC_FACE_NEG_X, BC_FACE_POS_X,
        BC_FACE_NEG_Y, BC_FACE_POS_Y,
        BC_FACE_NEG_Z, BC_FACE_POS_Z
    };

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_NOSLIP, &bc));

    for (size_t n = 0; n < sizeof(faces) / sizeof(faces[0]); ++n) {
        const BCFace face = faces[n];
        PetscInt ucont_k, ucont_j, ucont_i, ubcs_k, ubcs_j, ubcs_i;

        PetscCall(VecSet(user->Ucont, 5.0));
        PetscCall(VecSet(user->Bcs.Ubcs, 7.0));
        ctx.user = user;
        ctx.face_id = face;
        PetscCall(bc->Apply(bc, &ctx));

        PetscCall(GetRepresentativeFaceSlots(user, face, &ucont_k, &ucont_j, &ucont_i, &ubcs_k, &ubcs_j, &ubcs_i));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(0.0, GetFaceNormalComponent(ucont[ucont_k][ucont_j][ucont_i], face), 1.0e-12, "wall no-slip should zero the normal flux component"));
        PetscCall(PicurvAssertRealNear(0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].x, 1.0e-12, "wall no-slip should zero Ubcs.x"));
        PetscCall(PicurvAssertRealNear(0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].y, 1.0e-12, "wall no-slip should zero Ubcs.y"));
        PetscCall(PicurvAssertRealNear(0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].z, 1.0e-12, "wall no-slip should zero Ubcs.z"));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    }

    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/** @brief Sets every entry of a three-component vector to one Cartesian value. */
static PetscErrorCode SetUniformCartesian(Vec v, PetscReal x, PetscReal y, PetscReal z)
{
    PetscFunctionBeginUser;
    PetscCall(VecStrideSet(v, 0, x));
    PetscCall(VecStrideSet(v, 1, y));
    PetscCall(VecStrideSet(v, 2, z));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests the free-slip wall across the full face matrix on a Cartesian grid.
 *
 * With an adjacent velocity of (1, 2, 3) the boundary value is that velocity less its
 * component normal to the face, the normal flux vanishes, and the dummy cell mirrors the
 * interior: the normal component reversed, the tangential ones kept. That mirror is the
 * symmetry-plane condition.
 */
static PetscErrorCode TestWallFreeSlipHandlerFaceMatrix(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL, ***ubcs = NULL, ***ucat = NULL;
    const BCFace faces[] = {BC_FACE_NEG_X, BC_FACE_POS_X, BC_FACE_NEG_Y,
                            BC_FACE_POS_Y, BC_FACE_NEG_Z, BC_FACE_POS_Z};
    const PetscReal interior[3] = {1.0, 2.0, 3.0};

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_FREE_SLIP, &bc));
    PetscCall(PicurvAssertBool((PetscBool)(bc->UpdateUbcs != NULL),
                               "a free-slip wall refreshes its boundary value with the flow"));

    for (size_t n = 0; n < sizeof(faces) / sizeof(faces[0]); ++n) {
        const BCFace face = faces[n];
        const PetscInt axis = (PetscInt)face / 2;
        PetscInt ucont_k, ucont_j, ucont_i, ubcs_k, ubcs_j, ubcs_i;

        for (PetscInt f = 0; f < 6; ++f) user->boundary_faces[f].mathematical_type = WALL;
        PetscCall(VecSet(user->Ucont, 5.0));
        PetscCall(VecSet(user->Bcs.Ubcs, 7.0));
        PetscCall(SetUniformCartesian(user->Ucat, interior[0], interior[1], interior[2]));
        PetscCall(SetUniformCartesian(user->lUcat, interior[0], interior[1], interior[2]));
        ctx.user = user;
        ctx.face_id = face;
        PetscCall(bc->Apply(bc, &ctx));
        PetscCall(UpdateDummyCells(user, FIELD_ID_UCAT));

        PetscCall(GetRepresentativeFaceSlots(user, face, &ucont_k, &ucont_j, &ucont_i, &ubcs_k, &ubcs_j, &ubcs_i));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, &ucat));
        PetscCall(PicurvAssertRealNear(0.0, GetFaceNormalComponent(ucont[ucont_k][ucont_j][ucont_i], face), 1.0e-12,
                                       "a free-slip wall closes the face"));
        for (PetscInt c = 0; c < 3; ++c) {
            const PetscReal boundary = (&ubcs[ubcs_k][ubcs_j][ubcs_i].x)[c];
            const PetscReal dummy = (&ucat[ubcs_k][ubcs_j][ubcs_i].x)[c];

            PetscCall(PicurvAssertRealNear(c == axis ? 0.0 : interior[c], boundary, 1.0e-12,
                                           "the boundary value is the adjacent velocity less its normal part"));
            PetscCall(PicurvAssertRealNear(c == axis ? -interior[c] : interior[c], dummy, 1.0e-12,
                                           "the dummy cell is the mirror image of the interior one"));
        }
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, &ucat));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    }

    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests the free-slip wall against a face whose normal is not a grid axis.
 *
 * The -Zeta face metric is (0, 3, 4), so the unit normal is (0, 0.6, 0.8). An adjacent
 * velocity (1, 1, 1) has normal part 1.4 along it, leaving (1, 0.16, -0.12), whose flux
 * through the face is zero.
 */
static PetscErrorCode TestWallFreeSlipCurvilinearNormal(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***zet = NULL, ***ucont = NULL, ***ubcs = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(DMDAVecGetArray(user->fda, user->lZet, &zet));
    zet[0][3][3].x = 0.0;
    zet[0][3][3].y = 3.0;
    zet[0][3][3].z = 4.0;
    PetscCall(DMDAVecRestoreArray(user->fda, user->lZet, &zet));
    PetscCall(SetUniformCartesian(user->lUcat, 1.0, 1.0, 1.0));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_FREE_SLIP, &bc));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(bc->Apply(bc, &ctx));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertRealNear(0.0, ucont[0][3][3].z, 1.0e-12, "no flux through a tilted free-slip face"));
    PetscCall(PicurvAssertRealNear(1.0, ubcs[0][3][3].x, 1.0e-12, "the tangential x component is kept"));
    PetscCall(PicurvAssertRealNear(0.16, ubcs[0][3][3].y, 1.0e-12, "the normal part is removed from y"));
    PetscCall(PicurvAssertRealNear(-0.12, ubcs[0][3][3].z, 1.0e-12, "the normal part is removed from z"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests which faces exert shear, and that only a free-slip wall mirrors the eddy viscosity.
 */
static PetscErrorCode TestFreeSlipWallExertsNoShear(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscReal ***nu_t = NULL;
    const PetscInt mid = 3;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    user->boundary_faces[BC_FACE_NEG_X].handler_type = BC_HANDLER_WALL_NOSLIP;
    user->boundary_faces[BC_FACE_POS_X].mathematical_type = WALL;
    user->boundary_faces[BC_FACE_POS_X].handler_type = BC_HANDLER_WALL_FREE_SLIP;
    user->boundary_faces[BC_FACE_NEG_Y].mathematical_type = INLET;
    user->boundary_faces[BC_FACE_NEG_Y].handler_type = BC_HANDLER_INLET_PRESCRIBED_VELOCITY;
    PetscCall(PicurvAssertBool(BoundaryFaceHasWallShear(&user->boundary_faces[BC_FACE_NEG_X]),
                               "a no-slip wall exerts shear"));
    PetscCall(PicurvAssertBool((PetscBool)!BoundaryFaceHasWallShear(&user->boundary_faces[BC_FACE_POS_X]),
                               "a free-slip wall exerts none"));
    PetscCall(PicurvAssertBool((PetscBool)!BoundaryFaceHasWallShear(&user->boundary_faces[BC_FACE_NEG_Y]),
                               "an inlet is not a wall"));

    /* The minimal context carries no turbulence storage; this test owns its Nu_t. */
    PetscCall(DMCreateGlobalVector(user->da, &user->Nu_t));
    PetscCall(DMCreateLocalVector(user->da, &user->lNu_t));
    PetscCall(VecSet(user->Nu_t, 0.0));
    PetscCall(DMDAVecGetArray(user->da, user->Nu_t, &nu_t));
    for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; ++k)
        for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; ++j)
            for (PetscInt i = 1; i < user->info.mx - 1; ++i) nu_t[k][j][i] = 0.01 * i;
    PetscCall(DMDAVecRestoreArray(user->da, user->Nu_t, &nu_t));
    PetscCall(UpdateDummyCells(user, FIELD_ID_NU_T));
    PetscCall(DMDAVecGetArrayRead(user->da, user->Nu_t, &nu_t));
    PetscCall(PicurvAssertRealNear(0.01 * (user->info.mx - 2), nu_t[mid][mid][user->info.mx - 1], 0.0,
                                   "the eddy viscosity mirrors across a free-slip wall"));
    PetscCall(PicurvAssertRealNear(0.0, nu_t[mid][mid][0], 0.0,
                                   "a no-slip wall replaces the face value, so its dummy is not written"));
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Nu_t, &nu_t));
    PetscCall(VecDestroy(&user->Nu_t));
    PetscCall(VecDestroy(&user->lNu_t));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests a constant normal-speed source's flux accounting and face writes across all faces.
 */
static PetscErrorCode TestInletNormalSourceFaceMatrix(void)
{
    struct ConstantInletCase {
        BCFace face;
        PetscReal velocity;
        const char *value_text;
    };
    const struct ConstantInletCase cases[] = {
        {BC_FACE_NEG_X, 1.5, "1.5"},
        {BC_FACE_POS_X, 2.0, "2.0"},
        {BC_FACE_NEG_Y, 2.5, "2.5"},
        {BC_FACE_POS_Y, 3.0, "3.0"},
        {BC_FACE_NEG_Z, 3.5, "3.5"},
        {BC_FACE_POS_Z, 4.0, "4.0"},
    };
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));

    for (size_t n = 0; n < sizeof(cases) / sizeof(cases[0]); ++n) {
        const struct ConstantInletCase *test_case = &cases[n];
        BoundaryCondition *bc = NULL;
        PetscReal local_inflow = 0.0;
        PetscReal local_outflow = 0.0;
        PetscInt ucont_k, ucont_j, ucont_i, ubcs_k, ubcs_j, ubcs_i;
        const PetscReal expected_value = GetFaceOrientationSign(test_case->face) * test_case->velocity;
        const PetscReal expected_flux = GetFaceInteriorPointCount(user, test_case->face) * expected_value;

        PetscCall(VecSet(user->Ucont, 0.0));
        PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
        ResetBoundaryFaceConfig(&user->boundary_faces[test_case->face]);
        PetscCall(ConfigureNormalSourceInlet(user, test_case->face, test_case->value_text));

        ctx.user = user;
        ctx.face_id = test_case->face;
        PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
        PetscCall(bc->Initialize(bc, &ctx));
        PetscCall(bc->PreStep(bc, &ctx, &local_inflow, &local_outflow));
        PetscCall(PicurvAssertRealNear(0.0, local_inflow, 1.0e-12, "constant inlet PreStep should leave inflow unchanged"));
        PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "constant inlet PreStep should leave outflow unchanged"));
        PetscCall(bc->Apply(bc, &ctx));
        PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

        PetscCall(GetRepresentativeFaceSlots(user, test_case->face, &ucont_k, &ucont_j, &ucont_i, &ubcs_k, &ubcs_j, &ubcs_i));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(expected_value, GetFaceNormalComponent(ucont[ucont_k][ucont_j][ucont_i], test_case->face), 1.0e-12, "constant inlet should set the face-normal Ucont component"));
        PetscCall(PicurvAssertRealNear(expected_value, GetFaceNormalComponent(ubcs[ubcs_k][ubcs_j][ubcs_i], test_case->face), 1.0e-12, "constant inlet should set the face-normal Ubcs component"));
        PetscCall(PicurvAssertRealNear((test_case->face == BC_FACE_NEG_X || test_case->face == BC_FACE_POS_X) ? expected_value : 0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].x, 1.0e-12, "constant inlet should only set the expected Ubcs axis"));
        PetscCall(PicurvAssertRealNear((test_case->face == BC_FACE_NEG_Y || test_case->face == BC_FACE_POS_Y) ? expected_value : 0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].y, 1.0e-12, "constant inlet should only set the expected Ubcs axis"));
        PetscCall(PicurvAssertRealNear((test_case->face == BC_FACE_NEG_Z || test_case->face == BC_FACE_POS_Z) ? expected_value : 0.0, ubcs[ubcs_k][ubcs_j][ubcs_i].z, 1.0e-12, "constant inlet should only set the expected Ubcs axis"));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(expected_flux, local_inflow, 1.0e-12, "constant inlet PostStep should integrate the face flux with orientation"));
        PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "constant inlet should not add to outflow"));

        PetscCall(DestroyBoundaryHandler(&bc));
        ResetBoundaryFaceConfig(&user->boundary_faces[test_case->face]);
    }

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests a parabola written in the arc-length fractions on a tiny Z-face.
 */

static PetscErrorCode TestInletParabolicSourceBehavior(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));

    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "16*4.0*xi*(1-xi)*eta*(1-eta)"));

    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(4.0, ucont[0][3][3].z, 1.0e-12, "parabolic inlet should peak at the face centerline"));
    /* Five cells per axis: the wall-adjacent centre sits at xi = 0.1, so each factor is 0.36. */
    PetscCall(PicurvAssertRealNear(4.0 * 0.36 * 0.36, ucont[0][1][1].z, 1.0e-12,
                                   "parabolic inlet should vanish on the wall, not at the wall-adjacent centre"));
    PetscCall(PicurvAssertBool((PetscBool)(ucont[0][3][3].z > ucont[0][2][2].z), "parabolic inlet centerline should exceed off-center velocity"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    PetscCall(DestroyBoundaryHandler(&bc));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that a profile in one fraction is uniform along the other tangential axis.
 * @details A channel periodic in i has walls only in j, so its inlet is the parabola in eta.
 */
static PetscErrorCode TestInletOneAxisSourceIsUniformAlongTheOther(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "4*4.0*eta*(1-eta)"));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(4.0, ucont[0][3][1].z, 1.0e-12, "the xi axis carries no parabola factor"));
    PetscCall(PicurvAssertRealNear(ucont[0][3][1].z, ucont[0][3][4].z, 1.0e-12, "profile is uniform along xi"));
    PetscCall(PicurvAssertRealNear(4.0 * 0.36, ucont[0][1][3].z, 1.0e-12, "wall-bounded axis keeps its parabola"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    PetscCall(DestroyBoundaryHandler(&bc));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests a parabola in each face's two tangential fractions across all faces: its
 *        centreline, wall-adjacent value, and flux.
 */
static PetscErrorCode TestInletParabolicSourceFaceMatrix(void)
{
    const BCFace faces[] = {
        BC_FACE_NEG_X, BC_FACE_POS_X,
        BC_FACE_NEG_Y, BC_FACE_POS_Y,
        BC_FACE_NEG_Z, BC_FACE_POS_Z
    };
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));

    for (size_t n = 0; n < sizeof(faces) / sizeof(faces[0]); ++n) {
        const BCFace face = faces[n];
        BoundaryCondition *bc = NULL;
        PetscReal local_inflow = 0.0;
        PetscReal local_outflow = 0.0;
        PetscInt center_k, center_j, center_i;
        PetscInt off_k, off_j, off_i;
        PetscInt wall_k, wall_j, wall_i;
        PetscInt ubcs_center_k, ubcs_center_j, ubcs_center_i;
        const PetscReal expected_center = GetFaceOrientationSign(face) * 4.0;

        PetscCall(VecSet(user->Ucont, 0.0));
        PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
        const char *profile = (face == BC_FACE_NEG_X || face == BC_FACE_POS_X) ? "16*4.0*eta*(1-eta)*zeta*(1-zeta)"
                            : (face == BC_FACE_NEG_Y || face == BC_FACE_POS_Y) ? "16*4.0*xi*(1-xi)*zeta*(1-zeta)"
                            : "16*4.0*xi*(1-xi)*eta*(1-eta)";
        PetscCall(ConfigureNormalSourceInlet(user, face, profile));

        ctx.user = user;
        ctx.face_id = face;
        PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
        PetscCall(bc->Initialize(bc, &ctx));
        PetscCall(bc->PreStep(bc, &ctx, &local_inflow, &local_outflow));
        PetscCall(PicurvAssertRealNear(0.0, local_inflow, 1.0e-12, "parabolic inlet PreStep should leave inflow unchanged"));
        PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "parabolic inlet PreStep should leave outflow unchanged"));
        PetscCall(bc->Apply(bc, &ctx));
        PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

        PetscCall(GetParabolicSampleSlots(user, face,
                                          &center_k, &center_j, &center_i,
                                          &off_k, &off_j, &off_i,
                                          &wall_k, &wall_j, &wall_i,
                                          &ubcs_center_k, &ubcs_center_j, &ubcs_center_i));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(expected_center, GetFaceNormalComponent(ucont[center_k][center_j][center_i], face), 1.0e-12, "parabolic inlet should peak at the face centerline"));
        PetscCall(PicurvAssertRealNear(expected_center, GetFaceNormalComponent(ubcs[ubcs_center_k][ubcs_center_j][ubcs_center_i], face), 1.0e-12, "parabolic inlet should write the centerline boundary velocity"));
        PetscCall(PicurvAssertRealNear(expected_center * 0.36 * 0.36, GetFaceNormalComponent(ucont[wall_k][wall_j][wall_i], face), 1.0e-12,
                                       "parabolic inlet should take its wall-adjacent value, vanishing only on the wall"));
        PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(GetFaceNormalComponent(ucont[center_k][center_j][center_i], face)) >
                                               PetscAbsReal(GetFaceNormalComponent(ucont[off_k][off_j][off_i], face))),
                                   "parabolic inlet centerline magnitude should exceed the off-center magnitude"));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(local_inflow) > 0.0), "parabolic inlet PostStep should accumulate a non-zero flux"));
        PetscCall(PicurvAssertBool((PetscBool)((local_inflow > 0.0) == (GetFaceOrientationSign(face) > 0.0)),
                                   "parabolic inlet PostStep should preserve the face orientation"));
        PetscCall(PicurvAssertRealNear(0.0, local_outflow, 1.0e-12, "parabolic inlet should not add to outflow"));

        PetscCall(DestroyBoundaryHandler(&bc));
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
    }

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that a source in t is re-evaluated once per step, and that a bulk velocity
 *        rescales the face to its target mean normal speed each step.
 */
static PetscErrorCode TestInletSourceFollowsTimeAndBulkVelocity(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    PetscReal local_inflow = 0.0, local_outflow = 0.0, physical_time = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "1 + 10*t"));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(PicurvPhysicalTime(simCtx, simCtx->ti, &physical_time));
    /* A second pass in the same step, at a later stage time, keeps the step's value. */
    simCtx->ti += 0.05;
    PetscCall(bc->PreStep(bc, &ctx, &local_inflow, &local_outflow));
    PetscCall(bc->Apply(bc, &ctx));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear((1.0 + 10.0 * physical_time) / simCtx->scaling.U_ref, ucont[0][3][3].z, 1.0e-12,
                                   "a source in t takes the value at the step's time"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DestroyBoundaryHandler(&bc));

    /* A shape in xi rescaled to a bulk velocity of 3: on a uniform face the mean of xi is 1/2. */
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_0", "xi"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_bulk_velocity", "3.0"));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    local_inflow = 0.0;
    PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));
    PetscCall(PicurvAssertRealNear(3.0 / simCtx->scaling.U_ref * GetFaceInteriorPointCount(user, BC_FACE_NEG_Z),
                                   local_inflow, 1.0e-10, "the face flux is the bulk velocity times the open area"));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(2.0 * 3.0 * 0.1 / simCtx->scaling.U_ref, ucont[0][3][1].z, 1.0e-12,
                                   "the shape keeps its form: twice the bulk times xi"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_bulk_velocity"));

    PetscCall(DestroyBoundaryHandler(&bc));
    ResetBoundaryFaceConfig(&user->boundary_faces[BC_FACE_NEG_Z]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Runs the handler at one time as a new step of its own.
 */
static PetscErrorCode ApplyHandlerAtTime(BoundaryCondition *bc, BCContext *ctx, PetscInt step, PetscReal physical_time)
{
    SimCtx *simCtx = ctx->user->simCtx;

    PetscFunctionBeginUser;
    simCtx->step = step;
    simCtx->ti = physical_time * simCtx->scaling.L_ref / simCtx->scaling.U_ref;
    PetscCall(bc->PreStep(bc, ctx, NULL, NULL));
    PetscCall(bc->Apply(bc, ctx));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests a recording of Cartesian velocities: every component reaches the boundary, reversed flow
 *        is allowed, frames interpolate linearly in time, and past the end they repeat when asked
 *        and are refused when not.
 */
static PetscErrorCode TestInletRecordingOfCartesianVelocities(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL, ***ubcs = NULL;
    char path[PETSC_MAX_PATH_LEN];
    FILE *fd = NULL;
    const PetscReal w_of_frame[3] = {-1.0, 3.0, 5.0};

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 5, 5));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(PetscSNPrintf(path, sizeof(path), "/tmp/picurv_unit_recording_%d.picslice", (int)getpid()));
    fd = fopen(path, "w");
    PetscCheck(fd, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Could not open %s.", path);
    fprintf(fd, "PICSLICE\n3\n%d %d 3 0.1\n", (int)(user->JM - 1), (int)(user->IM - 1));
    for (PetscInt frame = 0; frame < 3; ++frame)
    for (PetscInt a = 0; a < user->JM - 1; ++a)
    for (PetscInt b = 0; b < user->IM - 1; ++b) fprintf(fd, "%.16e 7.0 %.16e\n", (double)(10 * a + b), (double)w_of_frame[frame]);
    fclose(fd);

    user->boundary_faces[BC_FACE_NEG_Z].face_id = BC_FACE_NEG_Z;
    user->boundary_faces[BC_FACE_NEG_Z].mathematical_type = INLET;
    user->boundary_faces[BC_FACE_NEG_Z].handler_type = BC_HANDLER_INLET_PRESCRIBED_VELOCITY;
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_id", "0"));
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_file", path));
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_repeat", "true"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_frame", "cartesian"));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_expr_0"));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));

    PetscCall(ApplyHandlerAtTime(bc, &ctx, 1, 0.05));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(PicurvAssertRealNear(1.0, ucont[0][1][1].z, 1.0e-12, "halfway between frames is their mean"));
    PetscCall(PicurvAssertRealNear(11.0, ubcs[0][2][2].x, 1.0e-12, "the file's first component is x, in row order"));
    PetscCall(PicurvAssertRealNear(7.0, ubcs[0][2][2].y, 1.0e-12, "the file's second component is y"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    PetscCall(ApplyHandlerAtTime(bc, &ctx, 2, 0.0));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(-1.0, ucont[0][1][1].z, 1.0e-12, "a frame may reverse the flow"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));

    /* Three frames 0.1 apart repeat every 0.3, the last blending back into the first. */
    PetscCall(ApplyHandlerAtTime(bc, &ctx, 3, 0.25));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(2.0, ucont[0][1][1].z, 1.0e-12, "past the last frame it blends into the first"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(ApplyHandlerAtTime(bc, &ctx, 4, 0.35));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(1.0, ucont[0][1][1].z, 1.0e-12, "a repeat starts again from the first frame"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DestroyBoundaryHandler(&bc));

    /* Without repeat the recording's end is a time the source does not define. */
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_id", "0"));
    PetscCall(AppendBCParam(&user->boundary_faces[BC_FACE_NEG_Z].params, "source_file", path));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyHandlerAtTime(bc, &ctx, 5, 0.2));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(5.0, ucont[0][1][1].z, 1.0e-12, "the last frame's own time is defined"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    simCtx->step = 6;
    simCtx->ti = 0.21 * simCtx->scaling.L_ref / simCtx->scaling.U_ref;
    PetscCall(PetscPushErrorHandler(PetscIgnoreErrorHandler, NULL));
    {
        PetscErrorCode past = bc->PreStep(bc, &ctx, NULL, NULL);
        PetscCall(PetscPopErrorHandler());
        PetscCall(PicurvAssertBool((PetscBool)(past != 0), "past the last frame without repeat is refused"));
    }
    PetscCall(DestroyBoundaryHandler(&bc));

    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_frame"));
    FreeBC_ParamList(user->boundary_faces[BC_FACE_NEG_Z].params);
    user->boundary_faces[BC_FACE_NEG_Z].params = NULL;
    remove(path);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that a flow-rate target sets the face's total flux, whatever its area, and that `r` is
 *        the distance from the face's centre.
 */
static PetscErrorCode TestInletFlowRateAndFaceRadius(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL, ***cent = NULL, centre;
    PetscReal local_inflow = 0.0, local_outflow = 0.0, area = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 5, 5));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(ConfigureNormalSourceInlet(user, BC_FACE_NEG_Z, "2.0"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_flow_rate", "8.0"));
    ctx.user = user;
    ctx.face_id = BC_FACE_NEG_Z;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));
    /* Each identity slot has unit solver area, so L_ref^2 physical. */
    PetscCall(PicurvAssertRealNear(8.0 / (simCtx->scaling.U_ref * simCtx->scaling.L_ref * simCtx->scaling.L_ref), local_inflow, 1.0e-10,
                                   "the face's flux is the flow rate"));
    /* The per-step record reads back the flow rate and its mean over the open area. */
    {
        char row[256] = {0}, path[PETSC_MAX_PATH_LEN + 16];
        FILE *record = NULL;
        double time = 0.0, face_area = 0.0, rate = 0.0;
        int step = 0;
        char face[32] = {0};
        PetscCall(PetscSNPrintf(simCtx->analysis_dir, sizeof(simCtx->analysis_dir), "/tmp/picurv_unit_inlet_%d", (int)getpid()));
        PetscCheck(mkdir(simCtx->analysis_dir, 0700) == 0, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Could not make the record's directory.");
        user->boundary_faces[BC_FACE_NEG_Z].handler = bc;
        PetscCall(LogPrescribedFlowDiagnostics(user));
        user->boundary_faces[BC_FACE_NEG_Z].handler = NULL;
        PetscCall(PetscSNPrintf(path, sizeof(path), "%s/inlet_flow.csv", simCtx->analysis_dir));
        record = fopen(path, "r");
        PetscCheck(record, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "The inlet-flow record was not written.");
        PetscCheck(fgets(row, sizeof(row), record) && fgets(row, sizeof(row), record), PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "No inlet-flow row.");
        fclose(record);
        PetscCheck(sscanf(row, "%d,%le,%31[^,],%le,%le", &step, &time, face, &face_area, &rate) == 5, PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "Bad row: %s", row);
        PetscCall(PicurvAssertRealNear(8.0, rate, 1.0e-8, "the record's flow rate is the target"));
        remove(path);
        rmdir(simCtx->analysis_dir);
    }
    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_flow_rate"));

    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_0", "r"));
    PetscCall(CalculateFaceCenterAndArea(user, BC_FACE_NEG_Z, &centre, &area));
    PetscCall(DMDAVecGetArray(user->fda, user->lCentz, &cent));
    cent[0][2][2].x = centre.x + 3.0;
    cent[0][2][2].y = centre.y + 4.0;
    cent[0][2][2].z = centre.z;
    PetscCall(DMDAVecRestoreArray(user->fda, user->lCentz, &cent));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_INLET_PRESCRIBED_VELOCITY, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(ApplyInletAcrossFirstSteps(bc, &ctx));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(PicurvAssertRealNear(5.0 * simCtx->scaling.L_ref / simCtx->scaling.U_ref, ucont[0][2][2].z, 1.0e-12,
                                   "r is the slot's distance from the face's centre"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_frame"));
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_expr_0"));
    ResetBoundaryFaceConfig(&user->boundary_faces[BC_FACE_NEG_Z]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests a moving wall on both a - and a + face: its velocity along the wall reaches the boundary
 *        value and the face stays closed, a slight tilt is removed, and a velocity through the wall
 *        is refused.
 */
static PetscErrorCode TestWallMovingAlongItself(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL, ***ubcs = NULL;
    const BCFace faces[2] = {BC_FACE_NEG_Y, BC_FACE_POS_Y};

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 5, 5));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_frame", "cartesian"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_0", "2.0"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_1", "0.02"));
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_2", "3.0"));
    ctx.user = user;
    for (PetscInt f = 0; f < 2; ++f) {
        const BCFace face = faces[f];
        const PetscInt layer = (face == BC_FACE_NEG_Y) ? 0 : user->info.my - 2;
        const PetscInt boundary = (face == BC_FACE_NEG_Y) ? 0 : user->info.my - 1;
        user->boundary_faces[face].face_id = face;
        user->boundary_faces[face].mathematical_type = WALL;
        user->boundary_faces[face].handler_type = BC_HANDLER_WALL_MOVING;
        PetscCall(AppendBCParam(&user->boundary_faces[face].params, "source_id", "0"));
        ctx.face_id = face;
        PetscCall(VecSet(user->Ucont, 9.0));
        PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_MOVING, &bc));
        PetscCall(PicurvAssertBool((PetscBool)(bc->priority == BC_PRIORITY_WALL), "a moving wall runs with the walls"));
        PetscCall(bc->Initialize(bc, &ctx));
        PetscCall(ApplyHandlerAtTime(bc, &ctx, 1 + f, 0.0));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(0.0, ucont[2][layer][2].y, 1.0e-12, "a moving wall closes its face"));
        PetscCall(PicurvAssertRealNear(2.0 / simCtx->scaling.U_ref, ubcs[2][boundary][2].x, 1.0e-12, "the wall moves in x"));
        PetscCall(PicurvAssertRealNear(0.0, ubcs[2][boundary][2].y, 1.0e-12, "a slight tilt through the wall is removed"));
        PetscCall(PicurvAssertRealNear(3.0 / simCtx->scaling.U_ref, ubcs[2][boundary][2].z, 1.0e-12, "the wall moves in z"));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DestroyBoundaryHandler(&bc));
    }
    PetscCall(PetscOptionsSetValue(NULL, "-face_source_0_expr_1", "1.0"));
    user->GridOrientation = 1;
    ctx.face_id = BC_FACE_NEG_Y;
    PetscCall(BoundaryCondition_Create(BC_HANDLER_WALL_MOVING, &bc));
    PetscCall(bc->Initialize(bc, &ctx));
    PetscCall(PetscPushErrorHandler(PetscIgnoreErrorHandler, NULL));
    {
        PetscErrorCode through = bc->PreStep(bc, &ctx, NULL, NULL);
        PetscCall(PetscPopErrorHandler());
        PetscCall(PicurvAssertBool((PetscBool)(through != 0), "a velocity through the wall is refused"));
    }
    PetscCall(DestroyBoundaryHandler(&bc));
    for (PetscInt c = 0; c < 3; ++c) {
        char option[64];
        PetscCall(PetscSNPrintf(option, sizeof(option), "-face_source_0_expr_%d", (int)c));
        PetscCall(PetscOptionsClearValue(NULL, option));
    }
    PetscCall(PetscOptionsClearValue(NULL, "-face_source_0_frame"));
    for (PetscInt f = 0; f < 2; ++f) ResetBoundaryFaceConfig(&user->boundary_faces[faces[f]]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests outlet conservation handler correction and post-step flux accounting.
 */

static PetscErrorCode TestOutletConservationHandlerBehavior(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    PetscReal global_inflow = 30.0;
    PetscReal global_farfield_in = 0.0;
    PetscReal global_farfield_out = 0.0;
    PetscReal global_outflow = 25.0;
    PetscReal local_inflow = 0.0;
    PetscReal local_outflow = 0.0;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ucat = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    simCtx->AreaOutSum = (PetscReal)(user->info.mx - 2) * (PetscReal)(user->info.my - 2);

    user->boundary_faces[BC_FACE_POS_Z].face_id = BC_FACE_POS_Z;
    user->boundary_faces[BC_FACE_POS_Z].mathematical_type = OUTLET;
    user->boundary_faces[BC_FACE_POS_Z].handler_type = BC_HANDLER_OUTLET_CONSERVATION;

    ctx.user = user;
    ctx.face_id = BC_FACE_POS_Z;
    ctx.global_inflow_sum = &global_inflow;
    ctx.global_farfield_inflow_sum = &global_farfield_in;
    ctx.global_farfield_outflow_sum = &global_farfield_out;
    ctx.global_outflow_sum = &global_outflow;

    PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
    PetscCall(bc->Apply(bc, &ctx));
    PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, &ucat));
    PetscCall(PicurvAssertRealNear(1.2, ucont[5][3][3].z, 1.0e-12, "outlet correction should add the expected flux trim"));
    PetscCall(PicurvAssertRealNear(1.0, ucat[5][3][3].z, 1.0e-12, "outlet handler should preserve the interior Ucat reference"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, &ucat));

    PetscCall(PicurvAssertRealNear(30.0, local_outflow, 1.0e-12, "outlet PostStep should report corrected flux"));
    PetscCall(PicurvAssertRealNear(0.0, local_inflow, 1.0e-12, "outlet handler should not accumulate inflow"));

    PetscCall(DestroyBoundaryHandler(&bc));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests outlet-conservation correction and flux accounting across all outlet faces.
 */
static PetscErrorCode TestOutletConservationHandlerFaceMatrix(void)
{
    const BCFace faces[] = {
        BC_FACE_NEG_X, BC_FACE_POS_X,
        BC_FACE_NEG_Y, BC_FACE_POS_Y,
        BC_FACE_NEG_Z, BC_FACE_POS_Z
    };
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BCContext ctx;
    Cmpnts ***ucont = NULL;
    Cmpnts ***ubcs = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));

    for (size_t n = 0; n < sizeof(faces) / sizeof(faces[0]); ++n) {
        const BCFace face = faces[n];
        BoundaryCondition *bc = NULL;
        PetscReal global_inflow = 0.0;
        PetscReal global_farfield_in = 0.0;
        PetscReal global_farfield_out = 0.0;
        PetscReal global_outflow = 0.0;
        PetscReal local_inflow = 0.0;
        PetscReal local_outflow = 0.0;
        PetscReal area = GetFaceInteriorPointCount(user, face);
        PetscInt ucont_k, ucont_j, ucont_i, ubcs_k, ubcs_j, ubcs_i;

        PetscCall(VecSet(user->Ucont, 0.0));
        PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
        user->boundary_faces[face].face_id = face;
        user->boundary_faces[face].mathematical_type = OUTLET;
        user->boundary_faces[face].handler_type = BC_HANDLER_OUTLET_CONSERVATION;
        user->simCtx->AreaOutSum = area;

        ctx.user = user;
        ctx.face_id = face;
        ctx.global_inflow_sum = &global_inflow;
        ctx.global_farfield_inflow_sum = &global_farfield_in;
        ctx.global_farfield_outflow_sum = &global_farfield_out;
        ctx.global_outflow_sum = &global_outflow;

        PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
        PetscCall(bc->PreStep(bc, &ctx, &local_inflow, &local_outflow));
        PetscCall(PicurvAssertRealNear(area, local_outflow, 1.0e-12, "outlet PreStep should measure the uncorrected face flux"));

        global_inflow = area + 0.2 * area;
        global_outflow = local_outflow;
        local_outflow = 0.0;
        PetscCall(bc->Apply(bc, &ctx));
        PetscCall(bc->PostStep(bc, &ctx, &local_inflow, &local_outflow));

        PetscCall(GetRepresentativeFaceSlots(user, face, &ucont_k, &ucont_j, &ucont_i, &ubcs_k, &ubcs_j, &ubcs_i));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(1.2, GetFaceNormalComponent(ucont[ucont_k][ucont_j][ucont_i], face), 1.0e-12, "outlet correction should add the configured flux trim"));
        PetscCall(PicurvAssertRealNear(1.0, ubcs[ubcs_k][ubcs_j][ubcs_i].x, 1.0e-12, "outlet handler should copy Ucat into Ubcs.x"));
        PetscCall(PicurvAssertRealNear(1.0, ubcs[ubcs_k][ubcs_j][ubcs_i].y, 1.0e-12, "outlet handler should copy Ucat into Ubcs.y"));
        PetscCall(PicurvAssertRealNear(1.0, ubcs[ubcs_k][ubcs_j][ubcs_i].z, 1.0e-12, "outlet handler should copy Ucat into Ubcs.z"));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucont, &ucont));
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(PicurvAssertRealNear(0.0, local_inflow, 1.0e-12, "outlet handler should not add to inflow"));
        PetscCall(PicurvAssertRealNear(1.2 * area, local_outflow, 1.0e-12, "outlet PostStep should report the corrected flux"));

        PetscCall(DestroyBoundaryHandler(&bc));
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
    }

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Sets the face-normal Ucat component of one cell and refreshes lUcat.
 */
static PetscErrorCode SetCellNormalVelocity(UserCtx *user, BCFace face, PetscInt k, PetscInt j, PetscInt i, PetscReal value)
{
    Cmpnts ***ucat = NULL;

    PetscFunctionBeginUser;
    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    if (face == BC_FACE_POS_X || face == BC_FACE_NEG_X) ucat[k][j][i].x = value;
    else if (face == BC_FACE_POS_Y || face == BC_FACE_NEG_Y) ucat[k][j][i].y = value;
    else ucat[k][j][i].z = value;
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
    PetscFunctionReturn(0);
}

/**
 * @brief Runs one outlet Apply with the given sums and returns the face's sample flux and total.
 */
static PetscErrorCode ApplyOutletAndMeasure(BoundaryCondition *bc, BCContext *ctx, BCFace face,
                                            PetscReal inflow, PetscReal outflow_measured,
                                            PetscReal *sample_flux, Cmpnts *sample_ubcs, PetscReal *total)
{
    PetscReal global_farfield = 0.0, local_inflow = 0.0, local_outflow = 0.0;
    PetscInt  ck, cj, ci, bk, bj, bi;
    Cmpnts ***ucont = NULL, ***ubcs = NULL;

    PetscFunctionBeginUser;
    ctx->global_inflow_sum = &inflow;
    ctx->global_outflow_sum = &outflow_measured;
    ctx->global_farfield_inflow_sum = &global_farfield;
    ctx->global_farfield_outflow_sum = &global_farfield;
    PetscCall(bc->Apply(bc, ctx));
    PetscCall(bc->PostStep(bc, ctx, &local_inflow, &local_outflow));
    PetscCall(GetRepresentativeFaceSlots(ctx->user, face, &ck, &cj, &ci, &bk, &bj, &bi));
    PetscCall(DMDAVecGetArrayRead(ctx->user->fda, ctx->user->Ucont, &ucont));
    PetscCall(DMDAVecGetArrayRead(ctx->user->fda, ctx->user->Bcs.Ubcs, &ubcs));
    *sample_flux = GetFaceNormalComponent(ucont[ck][cj][ci], face);
    *sample_ubcs = ubcs[bk][bj][bi];
    PetscCall(DMDAVecRestoreArrayRead(ctx->user->fda, ctx->user->Ucont, &ucont));
    PetscCall(DMDAVecRestoreArrayRead(ctx->user->fda, ctx->user->Bcs.Ubcs, &ubcs));
    *total = local_outflow;
    ctx->global_inflow_sum = NULL;
    ctx->global_outflow_sum = NULL;
    PetscFunctionReturn(0);
}

/**
 * @brief Tests the conservation outlet's backflow clip on +X, +Y, +Z and on -X, -Z.
 *
 * Fluxes are signed along +xi, so outflow is F > 0 on a positive face and F < 0 on a
 * negative one (an outlet there pairs with an inlet on the positive side); every value
 * below is multiplied by that outward sign s. On a 4 x 4 outlet with Ucat = s (1,1,1),
 * one sample cell is set per case:
 * - reversed (normal -0.5): the clip zeroes that face's flux and the normal Ubcs component,
 *   keeps the tangential ones, and scales the other faces so the total equals the inflow;
 * - slow but outflowing (0.1) with a negative uniform correction that would reverse it: the
 *   ratio rule keeps it positive without clipping, total still the inflow;
 * - control, nothing reversed: the uniform rule's value F + c*A exactly.
 * Fails if the trigger tests F instead of F + c*A, if psi is not re-normalised to the inflow,
 * if Ubcs keeps the reversed normal component, or if the clip touches an outlet it should not.
 */
static PetscErrorCode TestOutletConservationBackflowClip(void)
{
    const BCFace faces[] = {BC_FACE_POS_X, BC_FACE_POS_Y, BC_FACE_POS_Z, BC_FACE_NEG_X, BC_FACE_NEG_Z};
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BCContext ctx;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    ctx.user = user;

    for (size_t n = 0; n < sizeof(faces) / sizeof(faces[0]); ++n) {
        const BCFace face = faces[n];
        const PetscReal s = ((PetscInt)face % 2 == 0) ? -1.0 : 1.0;
        const PetscReal area = GetFaceInteriorPointCount(user, face);
        PetscInt ck, cj, ci, bk, bj, bi;
        PetscReal flux, total;
        Cmpnts ubcs;

        /* The flux slot of a positive face is its cell's index; a negative face's cell is 1. */
        PetscCall(GetRepresentativeFaceSlots(user, face, &ck, &cj, &ci, &bk, &bj, &bi));
        if (face == BC_FACE_NEG_X) ci = 1;
        if (face == BC_FACE_NEG_Z) ck = 1;
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
        user->boundary_faces[face].face_id = face;
        user->boundary_faces[face].mathematical_type = OUTLET;
        user->boundary_faces[face].handler_type = BC_HANDLER_OUTLET_CONSERVATION;
        simCtx->AreaOutSum = area;
        ctx.face_id = face;

        /* Reversed face: clipped, the rest scaled by area / (area - 1). */
        {
            BoundaryCondition *bc = NULL;
            PetscCall(VecSet(user->Ucat, s));
            PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.5 * s));
            PetscCall(VecSet(user->Ucont, 0.0));
            simCtx->step = 1;
            PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
            PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, s * area, s * (area - 1.5), &flux, &ubcs, &total));
            PetscCall(PicurvAssertRealNear(0.0, flux, 1.0e-14, "a reversed outlet face is clipped to zero flux"));
            PetscCall(PicurvAssertRealNear(0.0, GetFaceNormalComponent(ubcs, face), 1.0e-14,
                                           "a clipped face's Ubcs has no normal component"));
            PetscCall(PicurvAssertRealNear(2.0 * s, ubcs.x + ubcs.y + ubcs.z, 1.0e-14,
                                           "a clipped face's Ubcs keeps both tangential components"));
            PetscCall(PicurvAssertRealNear(s * area, total, 1.0e-12, "the clip conserves the inflow"));
            PetscCall(DestroyBoundaryHandler(&bc));
        }

        /* Slow face pushed negative by the correction: ratio rule, nothing clipped. */
        {
            BoundaryCondition *bc = NULL;
            const PetscReal measured = s * ((area - 1.0) + 0.1);
            const PetscReal inflow = measured - s * 0.5 * area; /* c = -0.5 s, against the outflow */
            PetscCall(VecSet(user->Ucat, s));
            PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, 0.1 * s));
            simCtx->step = 1;
            PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
            PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, inflow, measured, &flux, &ubcs, &total));
            PetscCall(PicurvAssertRealNear(0.1 * s * inflow / measured, flux, 1.0e-12,
                                           "a slow face is scaled, not reversed, when the correction would reverse it"));
            PetscCall(PicurvAssertRealNear(0.1 * s, GetFaceNormalComponent(ubcs, face), 1.0e-14,
                                           "an unclipped face keeps the copied Ubcs"));
            PetscCall(PicurvAssertRealNear(inflow, total, 1.0e-12, "the ratio rule conserves the inflow"));
            PetscCall(DestroyBoundaryHandler(&bc));
        }

        /* Control: nothing reversed, uniform rule to the bit. */
        {
            BoundaryCondition *bc = NULL;
            const PetscReal correction = -0.2;
            PetscCall(VecSet(user->Ucat, s));
            PetscCall(DMGlobalToLocalBegin(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
            PetscCall(DMGlobalToLocalEnd(user->fda, user->Ucat, INSERT_VALUES, user->lUcat));
            simCtx->step = 1;
            PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
            PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, s * (area + correction * area), s * area, &flux, &ubcs, &total));
            PetscCheck(flux == s + ((s * (area + correction * area)) - s * area) / area * 1.0, PETSC_COMM_SELF, PETSC_ERR_PLIB,
                       "an outlet with nothing reversed must keep the uniform correction exactly");
            PetscCall(DestroyBoundaryHandler(&bc));
        }
        ResetBoundaryFaceConfig(&user->boundary_faces[face]);
    }

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the backflow clip's rule and clipped set are frozen within a time step.
 *
 * The decision is taken at the step's first Apply and held: a reversed face that recovers
 * mid-step stays clipped, and a face that reverses mid-step after a no-clip decision keeps
 * the uniform rule; both are re-decided when the step advances. Fails if the decision is
 * re-taken on every Apply (which would make the Newton residual jump) or never re-taken.
 */
static PetscErrorCode TestOutletConservationClipFrozenPerStep(void)
{
    const BCFace face = BC_FACE_POS_Z;
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    BoundaryCondition *bc = NULL;
    BCContext ctx;
    PetscInt ck, cj, ci, bk, bj, bi;
    PetscReal flux, total, area;
    Cmpnts ubcs;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    area = GetFaceInteriorPointCount(user, face);
    simCtx->AreaOutSum = area;
    user->boundary_faces[face].face_id = face;
    user->boundary_faces[face].mathematical_type = OUTLET;
    user->boundary_faces[face].handler_type = BC_HANDLER_OUTLET_CONSERVATION;
    ctx.user = user;
    ctx.face_id = face;
    PetscCall(GetRepresentativeFaceSlots(user, face, &ck, &cj, &ci, &bk, &bj, &bi));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));

    /* Step 3 decides with a reversed face. */
    simCtx->step = 3;
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.5));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area - 1.5, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(0.0, flux, 1.0e-14, "step 3 clips the reversed face"));

    /* Same step, the face recovers: still clipped, total still conserved. */
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, 1.0));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(0.0, flux, 1.0e-14, "the clipped set is frozen within the step"));
    PetscCall(PicurvAssertRealNear(area, total, 1.0e-12, "a frozen clip still conserves the inflow"));

    /* Step 4 re-decides: nothing reversed, uniform. */
    simCtx->step = 4;
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(1.0, flux, 1.0e-14, "a new step re-decides the rule"));

    /* Same step, the face reverses: the uniform rule holds until the next step. */
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.5));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area - 1.5, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(-0.5 + 1.5 / area, flux, 1.0e-14, "the uniform rule is frozen within the step"));
    PetscCall(PicurvAssertRealNear(area, total, 1.0e-12, "the uniform rule conserves the inflow"));

    simCtx->step = 5;
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area - 1.5, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(0.0, flux, 1.0e-14, "the next step clips the face that reversed"));

    PetscCall(DestroyBoundaryHandler(&bc));
    ResetBoundaryFaceConfig(&user->boundary_faces[face]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/** @brief One parsed data row of `boundary_pressure.csv`: the step, the face and the clip columns. */
typedef struct {
    int    step, reversed, clipped, active;
    char   face[32];
    double area, fraction, psi;
} BoundaryPressureRow;

/**
 * @brief Reads the header and up to @p capacity data rows of `boundary_pressure.csv` in @p dir.
 */
static PetscErrorCode ReadBoundaryPressureRows(const char *dir, char *header, size_t header_len,
                                               BoundaryPressureRow *rows, PetscInt capacity, PetscInt *count)
{
    char  path[PETSC_MAX_PATH_LEN], line[1024];
    FILE *file;

    PetscFunctionBeginUser;
    *count = 0;
    header[0] = '\0';
    PetscCall(PetscSNPrintf(path, sizeof(path), "%s/boundary_pressure.csv", dir));
    file = fopen(path, "r");
    PetscCheck(file, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "boundary_pressure.csv was not written at %s", path);
    if (fgets(line, sizeof(line), file)) {
        line[strcspn(line, "\n")] = '\0';
        PetscCall(PetscStrncpy(header, line, header_len));
    }
    while (*count < capacity && fgets(line, sizeof(line), file)) {
        BoundaryPressureRow *r = &rows[*count];
        double time, pressure;
        char   type[32];

        if (sscanf(line, "%d,%lf,%31[^,],%31[^,],%lf,%lf,%d,%lf,%d,%d,%lf", &r->step, &time, r->face, type,
                   &r->area, &pressure, &r->reversed, &r->fraction, &r->clipped, &r->active, &r->psi) == 11) {
            (*count)++;
        }
    }
    fclose(file);
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that `boundary_pressure.csv` records the conservation outlet's backflow clip per step.
 *
 * A +Z conservation outlet of N unit-area faces, attached to the block so the
 * logger finds it, and LogBoundaryPressureDiagnostics() after each step's Apply:
 * - step 1, one face reversed (F = -0.5): 1 reversed face, area fraction 1/N, 1 clipped,
 *   clip active, psi = N/(N - 1);
 * - step 2, one slow face (F = 0.1) that the correction c = -0.5 would reverse: 1 reversed,
 *   0 clipped, clip active, psi = inflow / measured;
 * - step 3, uniform outflow: zeros and psi = 1;
 * - step 4, one face reversed and zero inflow: the clip rule is chosen but has nothing to
 *   scale, so the uniform rule writes the face: 1 reversed, 0 clipped, clip inactive, psi = 1;
 * - step 5, one face with a slightly inward copied flux (F = -0.1) that a positive correction
 *   c = 0.5 heals: the uniform rule runs, so 0 reversed and 0 clipped, psi = 1.
 * Fails if the columns are missing from the header, if reversed and clipped counts are
 * conflated, if the area fraction uses the wrong area, if a step that clipped nothing keeps
 * the previous step's record, if clip_active reports the chosen rule rather than what was
 * written, or if psi is not the applied one.
 */
static PetscErrorCode TestBoundaryPressureCsvRecordsOutletBackflowClip(void)
{
    const BCFace        face = BC_FACE_POS_Z;
    SimCtx             *simCtx = NULL;
    UserCtx            *user = NULL;
    BoundaryCondition  *bc = NULL;
    BCContext           ctx;
    PetscInt            ck, cj, ci, bk, bj, bi, count = 0;
    PetscReal           flux, total, area;
    Cmpnts              ubcs;
    char                tmpdir[PETSC_MAX_PATH_LEN], header[512];
    BoundaryPressureRow rows[6];
    PetscReal           measured, inflow;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&ctx, sizeof(ctx)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(PicurvPopulateIdentityMetrics(user));
    PetscCall(PicurvMakeTempDir(tmpdir, sizeof(tmpdir)));
    PetscCall(PetscStrncpy(simCtx->analysis_dir, tmpdir, sizeof(simCtx->analysis_dir)));
    PetscCall(VecSet(user->CellType, 0.0));
    PetscCall(DMGlobalToLocalBegin(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    PetscCall(DMGlobalToLocalEnd(user->da, user->CellType, INSERT_VALUES, user->lCellType));
    area = GetFaceInteriorPointCount(user, face);
    measured = (area - 1.0) + 0.1;     /* every face F = 1 but the slow one, F = 0.1 */
    inflow = measured - 0.5 * area;    /* c = -0.5, which reverses only the slow face */
    simCtx->AreaOutSum = area;
    user->boundary_faces[face].face_id = face;
    user->boundary_faces[face].mathematical_type = OUTLET;
    user->boundary_faces[face].handler_type = BC_HANDLER_OUTLET_CONSERVATION;
    ctx.user = user;
    ctx.face_id = face;
    PetscCall(GetRepresentativeFaceSlots(user, face, &ck, &cj, &ci, &bk, &bj, &bi));
    PetscCall(BoundaryCondition_Create(BC_HANDLER_OUTLET_CONSERVATION, &bc));
    user->boundary_faces[face].handler = bc;

    simCtx->step = 1;
    PetscCall(VecSet(user->Ucat, 1.0));
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.5));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area - 1.5, &flux, &ubcs, &total));
    PetscCall(LogBoundaryPressureDiagnostics(user));

    simCtx->step = 2;
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, 0.1));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, inflow, measured, &flux, &ubcs, &total));
    PetscCall(LogBoundaryPressureDiagnostics(user));

    simCtx->step = 3;
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, 1.0));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, area, area, &flux, &ubcs, &total));
    PetscCall(LogBoundaryPressureDiagnostics(user));

    /* Zero inflow: the clip rule is chosen but leaves nothing to scale, so the uniform rule runs. */
    simCtx->step = 4;
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.5));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, 0.0, area - 1.5, &flux, &ubcs, &total));
    PetscCall(LogBoundaryPressureDiagnostics(user));

    /* A slightly inward copied flux that the positive correction heals: no clip, nothing zeroed. */
    simCtx->step = 5;
    PetscCall(SetCellNormalVelocity(user, face, ck, cj, ci, -0.1));
    PetscCall(ApplyOutletAndMeasure(bc, &ctx, face, (area - 1.1) + 0.5 * area, area - 1.1, &flux, &ubcs, &total));
    PetscCall(PicurvAssertRealNear(-0.1 + 0.5, flux, 1.0e-12, "step 5: the uniform rule heals the slow face"));
    PetscCall(LogBoundaryPressureDiagnostics(user));

    if (simCtx->rank == 0) {
        PetscCall(ReadBoundaryPressureRows(tmpdir, header, sizeof(header), rows, 6, &count));
        PetscCall(PicurvAssertBool((PetscBool)(strcmp(header, "step,physical_time,face,type,area,mean_pressure,"
                                                       "reversed_faces,reversed_area_fraction,clipped_faces,"
                                                       "clip_active,psi") == 0),
                                   "boundary_pressure.csv header should end with the outlet clip columns"));
        PetscCall(PicurvAssertIntEqual(5, count, "one outlet row per step"));
        for (PetscInt n = 0; n < 5; n++) {
            PetscCall(PicurvAssertIntEqual(n + 1, rows[n].step, "rows should be in step order"));
            PetscCall(PicurvAssertRealNear(area, rows[n].area, 1.0e-12, "the row's open area"));
        }
        PetscCall(PicurvAssertIntEqual(1, rows[0].reversed, "step 1: one reversed face"));
        PetscCall(PicurvAssertRealNear(1.0 / area, rows[0].fraction, 1.0e-12, "step 1: reversed area fraction"));
        PetscCall(PicurvAssertIntEqual(1, rows[0].clipped, "step 1: the reversed face is clipped"));
        PetscCall(PicurvAssertIntEqual(1, rows[0].active, "step 1: the clip is active"));
        PetscCall(PicurvAssertRealNear(area / (area - 1.0), rows[0].psi, 1.0e-10, "step 1: psi"));
        PetscCall(PicurvAssertIntEqual(1, rows[1].reversed, "step 2: the correction would reverse the slow face"));
        PetscCall(PicurvAssertRealNear(1.0 / area, rows[1].fraction, 1.0e-12, "step 2: reversed area fraction"));
        PetscCall(PicurvAssertIntEqual(0, rows[1].clipped, "step 2: a slow outflowing face is not clipped"));
        PetscCall(PicurvAssertIntEqual(1, rows[1].active, "step 2: the clip rule scales the faces"));
        PetscCall(PicurvAssertRealNear(inflow / measured, rows[1].psi, 1.0e-10, "step 2: psi"));
        PetscCall(PicurvAssertIntEqual(0, rows[2].reversed, "step 3: nothing reversed"));
        PetscCall(PicurvAssertRealNear(0.0, rows[2].fraction, 0.0, "step 3: zero reversed area"));
        PetscCall(PicurvAssertIntEqual(0, rows[2].clipped, "step 3: nothing clipped"));
        PetscCall(PicurvAssertIntEqual(0, rows[2].active, "step 3: the clip is inactive"));
        PetscCall(PicurvAssertRealNear(1.0, rows[2].psi, 0.0, "step 3: psi is 1 without a clip"));
        PetscCall(PicurvAssertIntEqual(1, rows[3].reversed, "step 4: one reversed face"));
        PetscCall(PicurvAssertIntEqual(0, rows[3].clipped, "step 4: nothing is zeroed when the clip did not write"));
        PetscCall(PicurvAssertIntEqual(0, rows[3].active, "step 4: nothing to scale, so the clip did not write"));
        PetscCall(PicurvAssertRealNear(1.0, rows[3].psi, 0.0, "step 4: psi is 1 when the clip did not write"));
        PetscCall(PicurvAssertIntEqual(0, rows[4].reversed, "step 5: the correction leaves nothing reversed"));
        PetscCall(PicurvAssertIntEqual(0, rows[4].clipped, "step 5: an inward copied flux is not counted unless zeroed"));
        PetscCall(PicurvAssertIntEqual(0, rows[4].active, "step 5: the clip is inactive"));
        PetscCall(PicurvAssertRealNear(1.0, rows[4].psi, 0.0, "step 5: psi is 1 without a clip"));
    }

    user->boundary_faces[face].handler = NULL;
    PetscCall(DestroyBoundaryHandler(&bc));
    ResetBoundaryFaceConfig(&user->boundary_faces[face]);
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests non-periodic cell-field finalization without modifying Ucont.
 */
static PetscErrorCode TestFinalizePostProjectionCellFieldsNonPeriodic(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    Cmpnts ***ucat = NULL;
    Cmpnts ***lucat = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(VecSet(user->Ucat, 4.0));
    PetscCall(VecSet(user->Bcs.Ubcs, 1.0));
    PetscCall(VecSet(user->P, 3.0));
    PetscCall(VecSet(user->Ucont, 7.0));

    PetscCall(FinalizePostProjectionCellFields(user));

    PetscCall(PicurvAssertVecConstant(user->Ucont, 7.0, 1.0e-12,
                                      "post-projection cell finalization must preserve non-periodic Ucont"));
    PetscCall(PicurvAssertVecConstant(user->P, 3.0, 1.0e-12,
                                      "constant pressure should remain unchanged during cell finalization"));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->lUcat, &lucat));
    PetscCall(PicurvAssertRealNear(-2.0, ucat[2][2][0].x, 1.0e-12,
                                    "non-periodic Ucat dummy face should use Ubcs extrapolation"));
    PetscCall(PicurvAssertRealNear(-2.0, lucat[2][2][0].x, 1.0e-12,
                                    "non-periodic local Ucat should contain the finalized dummy face"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->lUcat, &lucat));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief EnforceRHSBoundaryConditions() must zero a row exactly when it is not an unknown.
 *
 * This is the invariant that ties the residual path to ClassifyMomentumRow(). It is
 * checked across a non-periodic, a singly-periodic and a fully-periodic configuration
 * because the defect it guards against was visible only when an axis was periodic:
 * the duplicate column at index 0 was left unzeroed, so ComputeTotalResidual()'s BDF
 * term accumulated there on every call and the residual norm stopped describing the
 * state. A sentinel fill makes an untouched row detectable rather than accidentally
 * correct.
 */
static PetscErrorCode TestEnforceRHSBoundaryConditionsMatchesRowClassification(void)
{
    const struct {
        const char *label;
        PetscBool   x_periodic, y_periodic, z_periodic;
    } configs[] = {
        {"non-periodic",     PETSC_FALSE, PETSC_FALSE, PETSC_FALSE},
        {"xi-periodic",      PETSC_TRUE,  PETSC_FALSE, PETSC_FALSE},
        {"fully-periodic",   PETSC_TRUE,  PETSC_TRUE,  PETSC_TRUE },
    };
    const PetscScalar sentinel = 7.0;

    PetscFunctionBeginUser;
    for (size_t c = 0; c < sizeof(configs) / sizeof(configs[0]); ++c) {
        SimCtx  *simCtx = NULL;
        UserCtx *user = NULL;
        Cmpnts ***rhs = NULL;
        const PetscBool periodic[3] = {configs[c].x_periodic, configs[c].y_periodic, configs[c].z_periodic};
        const BCFace neg_face[3] = {BC_FACE_NEG_X, BC_FACE_NEG_Y, BC_FACE_NEG_Z};
        const BCFace pos_face[3] = {BC_FACE_POS_X, BC_FACE_POS_Y, BC_FACE_POS_Z};

        PetscCall(PicurvCreateMinimalContextsWithPeriodicity(&simCtx, &user, 6, 6, 6,
                                                             configs[c].x_periodic,
                                                             configs[c].y_periodic,
                                                             configs[c].z_periodic));
        for (PetscInt axis = 0; axis < 3; ++axis) {
            const BCType type = periodic[axis] ? PERIODIC : WALL;
            user->boundary_faces[neg_face[axis]].mathematical_type = type;
            user->boundary_faces[pos_face[axis]].mathematical_type = type;
        }

        PetscCall(VecDuplicate(user->Ucont, &user->Rhs));
        PetscCall(VecSet(user->Rhs, sentinel));
        PetscCall(EnforceRHSBoundaryConditions(user));

        PetscCall(DMDAVecGetArrayRead(user->fda, user->Rhs, &rhs));
        for (PetscInt k = user->info.zs; k < user->info.zs + user->info.zm; ++k) {
            for (PetscInt j = user->info.ys; j < user->info.ys + user->info.ym; ++j) {
                for (PetscInt i = user->info.xs; i < user->info.xs + user->info.xm; ++i) {
                    const PetscScalar *row = &rhs[k][j][i].x;
                    for (PetscInt component = 0; component < 3; ++component) {
                        PetscInt ri, rj, rk;
                        const MomentumRowType type =
                            ClassifyMomentumRow(user, i, j, k, component, &ri, &rj, &rk);
                        const PetscScalar expected = (type == MOM_ROW_PHYSICAL) ? sentinel : 0.0;
                        char context[192];

                        PetscCall(PetscSNPrintf(context, sizeof(context),
                            "%s: row (i=%d,j=%d,k=%d,c=%d) classified %d must be %s",
                            configs[c].label, (int)i, (int)j, (int)k, (int)component, (int)type,
                            (type == MOM_ROW_PHYSICAL) ? "left untouched" : "zeroed"));
                        PetscCall(PicurvAssertRealNear((PetscReal)expected, (PetscReal)row[component],
                                                       1.0e-14, context));
                    }
                }
            }
        }
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Rhs, &rhs));

        PetscCall(VecDestroy(&user->Rhs));
        PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    }
    PetscFunctionReturn(0);
}

/**
 * @brief Allocates the wall-model storage the way production allocates it.
 *
 * Production creates each global on `da` and ghosts it into the local view. A fixture
 * that allocates differently - a different DM, only one of a pair, or only one of the
 * fields the same block creates - tests a layout the solver never uses, which is how a
 * DM/dof mismatch survived in `ApplyWallFunction` while these cases passed. The wall
 * eddy viscosity is allocated in that same block and cleared at the top of every pass,
 * so a fixture omitting it dereferences a null vector before reaching any assertion.
 * Every wall case routes through here so the two cannot drift.
 */
static PetscErrorCode SeedWallFrictionVelocityStorage(UserCtx *user)
{
    PetscFunctionBeginUser;
    PetscCall(DMCreateGlobalVector(user->da, &user->Friction_Velocity));
    PetscCall(VecSet(user->Friction_Velocity, 0.0));
    PetscCall(DMCreateLocalVector(user->da, &user->lFriction_Velocity));
    PetscCall(VecSet(user->lFriction_Velocity, 0.0));
    PetscCall(DMCreateGlobalVector(user->fda, &user->Wall_Stress));
    PetscCall(VecSet(user->Wall_Stress, 0.0));
    PetscCall(DMCreateLocalVector(user->fda, &user->lWall_Stress));
    PetscCall(VecSet(user->lWall_Stress, 0.0));
    PetscFunctionReturn(0);
}

/**
 * @brief Seeds the fields ApplyWallFunction() reads, for walls on xi and eta faces.
 *
 * A uniform velocity and unit metrics on both wall orientations make the wall distances
 * and face normals analytically known, so the test can reproduce the model's own
 * arithmetic without copying the integration's index choices.
 */
static PetscErrorCode SeedWallFunctionFixture(UserCtx *user, Cmpnts velocity)
{
    Cmpnts ***ucat = NULL, ***csi = NULL, ***eta = NULL;
    PetscReal ***aj = NULL;
    DMDALocalInfo info = user->info;

    PetscFunctionBeginUser;
    PetscCall(VecSet(user->Aj, 1.0));
    PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMDAVecGetArray(user->fda, user->Csi, &csi));
    PetscCall(DMDAVecGetArray(user->fda, user->Eta, &eta));
    PetscCall(DMDAVecGetArray(user->da, user->Aj, &aj));
    for (PetscInt k = info.zs; k < info.zs + info.zm; ++k)
        for (PetscInt j = info.ys; j < info.ys + info.ym; ++j)
            for (PetscInt i = info.xs; i < info.xs + info.xm; ++i) {
                ucat[k][j][i] = velocity;
                csi[k][j][i] = (Cmpnts){.x = 1.0, .y = 0.0, .z = 0.0};
                eta[k][j][i] = (Cmpnts){.x = 0.0, .y = 1.0, .z = 0.0};
                aj[k][j][i] = 1.0;
            }
    PetscCall(DMDAVecRestoreArray(user->da, user->Aj, &aj));
    PetscCall(DMDAVecRestoreArray(user->fda, user->Eta, &eta));
    PetscCall(DMDAVecRestoreArray(user->fda, user->Csi, &csi));
    PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
    PetscCall(DMGlobalToLocalBegin(user->da, user->Aj, INSERT_VALUES, user->lAj));
    PetscCall(DMGlobalToLocalEnd(user->da, user->Aj, INSERT_VALUES, user->lAj));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Csi, INSERT_VALUES, user->lCsi));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Csi, INSERT_VALUES, user->lCsi));
    PetscCall(DMGlobalToLocalBegin(user->fda, user->Eta, INSERT_VALUES, user->lEta));
    PetscCall(DMGlobalToLocalEnd(user->fda, user->Eta, INSERT_VALUES, user->lEta));
    PetscFunctionReturn(PETSC_SUCCESS);
}

/**
 * @brief Tests that the wall-function integration reproduces the model it dispatches to.
 *
 * The kernels are covered separately; what is unverified without this is the wiring
 * around them, where the plausible failures are silent. Feeding the reference and
 * boundary wall distances in the wrong order, taking the reference velocity from the
 * wrong cell, or orienting the stress wrongly all still produce a plausible-looking
 * stress. The checks here: the stored friction velocity inverts the log law at the
 * reference cell's distance; the stored stress is u_tau^2 along the flow, in the face's
 * dummy cell; and the resolved velocity is left exactly as it was.
 */
static PetscErrorCode TestApplyWallFunctionMatchesTheLogLawItDispatches(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    Cmpnts    ***ucat = NULL, ***ubcs = NULL;
    PetscReal ***utau = NULL;
    const PetscReal speed = 1.0;
    const PetscReal roughness = 1.0e-16;   /* smooth wall */
    PetscReal    kinematic_viscosity, distance_first, distance_second;
    PetscReal    stored_utau, reference_check, first_speed, stored_stress;
    Cmpnts    ***stress = NULL;
    PetscReal    untouched_before = 0.0, untouched_after = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wall_roughness_height = roughness;
    kinematic_viscosity = 1.0 / simCtx->ren;

    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = speed, .z = 0.0}));

    /* With unit Jacobians and a unit face area the model's distances are exact:
       the first cell centre sits half a cell from the wall, the second one and a
       half. Reproducing them here rather than reading them back is what makes a
       swapped-distance wiring error detectable. */
    distance_first = 0.5;
    distance_second = 2.0 * distance_first + 0.5;

    /* Disabled: the routine must not touch the field at all. */
    simCtx->wallfunction = 0;
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    untouched_before = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(ApplyWallFunction(user));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    untouched_after = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(PicurvAssertRealNear(untouched_before, untouched_after, 0.0,
                                   "a disabled wall function must leave the velocity untouched"));

    /* Enabled: the law is evaluated and its stress stored; the velocity is not modified. */
    simCtx->wallfunction = 1;
    PetscCall(ApplyWallFunction(user));

    PetscCall(DMDAVecGetArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
    stored_utau = utau[2][2][1];
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
    PetscCall(PicurvAssertBool((PetscBool)(stored_utau > 0.0),
                               "the integration must store a positive friction velocity"));

    /* The stored friction velocity must be the one that reproduces the *reference*
       cell's speed at the *reference* distance. Swapping the two distances passes the
       next check but fails this one. */
    reference_check = u_hydset_roughness(kinematic_viscosity, distance_second,
                                         stored_utau, roughness);
    PetscCall(PicurvAssertRealNear(speed, reference_check, 1.0e-6,
                                   "the friction velocity must invert the log law at the "
                                   "reference cell's distance"));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    first_speed = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(PicurvAssertRealNear(speed, first_speed, 0.0,
                                   "the wall model must leave the resolved first-cell velocity untouched"));

    /* The -Xi face's dummy cell holds the stress, oriented as that face's flux: +u_tau^2
       along the flow (the first cell's term is minus it, a drag). */
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Wall_Stress, (const Cmpnts ***)&stress));
    stored_stress = stress[2][2][0].y;
    PetscCall(PicurvAssertRealNear(0.0, stress[2][2][0].x, 0.0, "the stress has no wall-normal part"));
    PetscCall(PicurvAssertRealNear(0.0, stress[2][2][0].z, 0.0, "the stress follows the flow direction"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Wall_Stress, (const Cmpnts ***)&stress));
    PetscCall(PicurvAssertRealNear(stored_utau * stored_utau, stored_stress, 1.0e-12,
                                   "the stored stress must be u_tau^2 along the flow"));
    (void)distance_first;

    /* The ghost row carries no boundary velocity of its own. */
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Bcs.Ubcs, (const Cmpnts ***)&ubcs));
    PetscCall(PicurvAssertRealNear(0.0, ubcs[2][2][0].y, 0.0,
                                   "the wall ghost row must carry a zero boundary velocity"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Bcs.Ubcs, (const Cmpnts ***)&ubcs));

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the model selector actually changes which law is applied.
 *
 * The selector was previously validated in the configuration layer and then dropped, so
 * every case ran the log law whatever it asked for. Distinct laws must produce distinct
 * friction velocities from identical inputs, or the selector is decorative again.
 */
static PetscErrorCode TestWallFunctionModelSelectorChoosesTheLaw(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    PetscReal ***utau = NULL;
    PetscReal    corrected[4] = {0.0, 0.0, 0.0, 0.0};
    const PetscInt models[3] = {WALL_FUNCTION_LOG_LAW, WALL_FUNCTION_WERNER, WALL_FUNCTION_CABOT};

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wall_roughness_height = 1.0e-16;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;

    for (PetscInt m = 0; m < 3; ++m) {
        PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = 1.0, .z = 0.0}));
        simCtx->wallfunction = models[m];
        PetscCall(ApplyWallFunction(user));
        PetscCall(DMDAVecGetArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
        corrected[m] = utau[2][2][1];
        PetscCall(DMDAVecRestoreArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
        PetscCall(PicurvAssertBool((PetscBool)(corrected[m] > 0.0 && corrected[m] < 1.0),
                                   "every wall model must report a friction velocity below the flow speed"));
    }

    /* Each law has its own profile, so no two may coincide. */
    PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(corrected[0] - corrected[1]) > 1.0e-9),
                               "the Werner-Wengle model must differ from the log law"));
    PetscCall(PicurvAssertBool((PetscBool)(PetscAbsReal(corrected[0] - corrected[2]) > 1.0e-9),
                               "the Cabot model must differ from the log law"));

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that a face which is not a wall is left alone by the wall function.
 */
static PetscErrorCode TestApplyWallFunctionSkipsNonWallFaces(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    Cmpnts    ***ucat = NULL;
    PetscReal    before = 0.0, after = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wallfunction = 1;
    simCtx->wall_roughness_height = 1.0e-16;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    /* Every face left at its default, so none is a wall. */
    PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = 1.0, .z = 0.0}));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    before = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(ApplyWallFunction(user));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    after = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));

    PetscCall(PicurvAssertRealNear(before, after, 0.0,
                                   "a face that is not a wall must not be corrected"));
    {
        PetscReal stress_norm = 0.0;
        PetscCall(VecNorm(user->Wall_Stress, NORM_INFINITY, &stress_norm));
        PetscCall(PicurvAssertRealNear(0.0, stress_norm, 0.0, "a face that is not a wall carries no wall stress"));
    }

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the wall model leaves a free-slip wall alone.
 */
static PetscErrorCode TestApplyWallFunctionSkipsFreeSlipWalls(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    Cmpnts    ***ucat = NULL;
    PetscReal    before = 0.0, after = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wallfunction = 1;
    simCtx->wall_roughness_height = 1.0e-16;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    user->boundary_faces[BC_FACE_NEG_X].handler_type = BC_HANDLER_WALL_FREE_SLIP;
    PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = 1.0, .z = 0.0}));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    before = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(ApplyWallFunction(user));
    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    after = ucat[2][2][1].y;
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(PicurvAssertRealNear(before, after, 0.0, "a free-slip wall carries no wall model"));
    {
        PetscReal stress_norm = 0.0;
        PetscCall(VecNorm(user->Wall_Stress, NORM_INFINITY, &stress_norm));
        PetscCall(PicurvAssertRealNear(0.0, stress_norm, 0.0, "a free-slip wall carries no wall stress"));
    }

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that every wall law's friction velocity responds to the flow it is given.
 *
 * A law that ignores the resolved velocity and reports a fixed number still slows the
 * first cell and still differs from the other laws, so the selector test above passes
 * over it. Driving a law at two different speeds and requiring the friction velocity to
 * follow is what distinguishes a model from a constant.
 *
 * All three laws are covered. Werner-Wengle is the reason this case exists: it used to
 * report its Newton initial guess rather than solving, so every wall cell in a run
 * carried the same u_tau while still slowing the cell and still differing from the other
 * laws, which is everything the selector test above checks.
 */
static PetscErrorCode TestWallModelFrictionVelocityRespondsToTheFlow(void)
{
    SimCtx        *simCtx = NULL;
    UserCtx       *user = NULL;
    PetscReal   ***utau = NULL;
    const PetscInt models[3] = {WALL_FUNCTION_LOG_LAW, WALL_FUNCTION_WERNER,
                                WALL_FUNCTION_CABOT};
    const char    *names[3] = {"the log law must respond to the flow it is given",
                               "Werner-Wengle must respond to the flow it is given",
                               "Cabot must respond to the flow it is given"};
    const PetscReal speeds[2] = {0.5, 2.0};

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wall_roughness_height = 1.0e-16;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;

    for (PetscInt m = 0; m < 3; ++m) {
        PetscReal stored[2] = {0.0, 0.0};

        simCtx->wallfunction = models[m];
        for (PetscInt s = 0; s < 2; ++s) {
            PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = speeds[s], .z = 0.0}));
            PetscCall(ApplyWallFunction(user));
            PetscCall(DMDAVecGetArrayRead(user->da, user->Friction_Velocity,
                                          (const PetscReal ***)&utau));
            stored[s] = utau[2][2][1];
            PetscCall(DMDAVecRestoreArrayRead(user->da, user->Friction_Velocity,
                                              (const PetscReal ***)&utau));
            PetscCall(PicurvAssertBool((PetscBool)(stored[s] > 0.0),
                                       "a wall law must report a positive friction velocity"));
        }

        /* Faster flow, more wall stress. Any law that reports its initial guess, or any
           other constant, fails here whatever that constant is. */
        PetscCall(PicurvAssertBool((PetscBool)(stored[1] > stored[0] * 1.05),
                                   names[m]));
    }

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the friction-velocity storage matches what the field catalog declares.
 *
 * The wall model reaches its storage through a DM, and PETSc only rejects a mismatched
 * DM/vector pairing at the moment of access - inside a branch that runs only when wall
 * functions are enabled on a case that has a WALL face. That is how storage created from
 * a dof-3 DM and read through a dof-1 one stayed latent. Comparing the allocation against
 * the catalog descriptor turns that into a failure here.
 */
static PetscErrorCode TestWallFrictionVelocityStorageMatchesTheCatalog(void)
{
    SimCtx                *simCtx = NULL;
    UserCtx               *user = NULL;
    const FieldDescriptor *descriptor = NULL;
    FieldView              view;
    PetscInt               global_size = 0, local_size = 0;
    PetscInt               xm = 0, ym = 0, zm = 0, gxm = 0, gym = 0, gzm = 0;
    PetscReal           ***utau = NULL;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    PetscCall(SeedWallFrictionVelocityStorage(user));

    PetscCall(FieldGetDescriptor(FIELD_ID_U_TAU, &descriptor));
    PetscCall(PicurvAssertBool((PetscBool)(descriptor->dof == 1),
                               "the friction velocity is one scalar per cell"));
    PetscCall(PicurvAssertBool((PetscBool)(descriptor->dm_kind == FIELD_DM_DA),
                               "a scalar cell field belongs on the dof-1 DM"));

    PetscCall(FieldGetView(user, FIELD_ID_U_TAU, &view));
    PetscCall(PicurvAssertBool((PetscBool)(view.global_vec == user->Friction_Velocity &&
                                           view.local_vec == user->lFriction_Velocity),
                               "the catalog must resolve to the vectors setup allocated"));

    /* The sizes the DM implies, against the sizes the vectors actually have. */
    PetscCall(DMDAGetCorners(user->da, NULL, NULL, NULL, &xm, &ym, &zm));
    PetscCall(DMDAGetGhostCorners(user->da, NULL, NULL, NULL, &gxm, &gym, &gzm));
    PetscCall(VecGetLocalSize(user->Friction_Velocity, &global_size));
    PetscCall(VecGetLocalSize(user->lFriction_Velocity, &local_size));
    PetscCall(PicurvAssertBool((PetscBool)(global_size == xm * ym * zm * descriptor->dof),
                               "the global friction velocity must match the owned extent"));
    PetscCall(PicurvAssertBool((PetscBool)(local_size == gxm * gym * gzm * descriptor->dof),
                               "the local friction velocity must match the ghosted extent"));

    /* The access the wall model itself performs. A mismatched pairing fails right here. */
    PetscCall(DMDAVecGetArray(user->da, user->Friction_Velocity, &utau));
    PetscCall(DMDAVecRestoreArray(user->da, user->Friction_Velocity, &utau));

    /* The wall stress is a vector per wall-face element, on the dof-3 DM. */
    PetscCall(FieldGetDescriptor(FIELD_ID_WALL_STRESS, &descriptor));
    PetscCall(PicurvAssertBool((PetscBool)(descriptor->dof == 3 && descriptor->dm_kind == FIELD_DM_FDA),
                               "the wall stress is a vector on the dof-3 DM"));
    PetscCall(FieldGetView(user, FIELD_ID_WALL_STRESS, &view));
    PetscCall(PicurvAssertBool((PetscBool)(view.global_vec == user->Wall_Stress &&
                                           view.local_vec == user->lWall_Stress),
                               "the catalog must resolve to the wall-stress vectors setup allocated"));
    {
        Cmpnts ***stress = NULL;
        PetscCall(DMDAVecGetArray(user->fda, user->Wall_Stress, &stress));
        PetscCall(DMDAVecRestoreArray(user->fda, user->Wall_Stress, &stress));
    }

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that a cell beside two walls gets one independent stress per wall face.
 *
 * The edge cell is where the previous design overwrote one velocity twice, the second wall
 * reading the first wall's output as its reference. Here each face must store its own
 * stress in its own dummy cell from its own reference cell, the resolved velocity must not
 * move, the cell's friction velocity must be the RMS over its two faces, and each face
 * element must count once in the diagnostics.
 */
static PetscErrorCode TestWallModelEdgeCellHasOneStressPerWall(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    Cmpnts    ***ucat = NULL, ***stress = NULL;
    PetscReal ***utau = NULL;
    const PetscReal speed = 1.0;
    DMDALocalInfo info;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wall_roughness_height = 1.0e-16;
    simCtx->wallfunction = WALL_FUNCTION_WERNER;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    user->boundary_faces[BC_FACE_NEG_Y].mathematical_type = WALL;
    info = user->info;

    /* Flow along zeta, tangential to both walls. */
    PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = 0.0, .z = speed}));

    PetscCall(ApplyWallFunction(user));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));
    PetscCall(PicurvAssertRealNear(speed, ucat[2][1][1].z, 0.0, "the edge cell's resolved velocity must not move"));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, (const Cmpnts ***)&ucat));

    PetscCall(DMDAVecGetArrayRead(user->fda, user->Wall_Stress, (const Cmpnts ***)&stress));
    PetscCall(DMDAVecGetArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
    {
        /* Uniform flow: both walls see the same reference speed at the same distance, so
           each stores the same stress, and the cell's RMS equals either face's u_tau. */
        const PetscReal x_wall = stress[2][1][0].z;   /* -Xi face of cell (i=1, j=1) */
        const PetscReal y_wall = stress[2][0][1].z;   /* -Eta face of the same cell */
        PetscCall(PicurvAssertBool((PetscBool)(x_wall > 0.0 && y_wall > 0.0),
                                   "both wall faces of the edge cell must carry a stress along the flow"));
        PetscCall(PicurvAssertRealNear(x_wall, y_wall, 1.0e-12,
                                       "each face must read its own unmodified reference, so the two agree"));
        PetscCall(PicurvAssertRealNear(PetscSqrtReal(x_wall), utau[2][1][1], 1.0e-12,
                                       "the edge cell's friction velocity is the RMS over its wall faces"));
        PetscCall(PicurvAssertRealNear(x_wall, stress[2][2][0].z, 1.0e-12,
                                       "the edge cell's -Xi stress must equal a mid-face element's"));
    }
    PetscCall(DMDAVecRestoreArrayRead(user->da, user->Friction_Velocity, (const PetscReal ***)&utau));
    PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Wall_Stress, (const Cmpnts ***)&stress));

    /* (my-2)(mz-2) elements on the -Xi face and (mx-2)(mz-2) on the -Eta face. */
    PetscCall(PicurvAssertBool((PetscBool)(user->wall_diagnostics.cells ==
                                           (info.my - 2) * (info.mz - 2) + (info.mx - 2) * (info.mz - 2)),
                               "each wall-face element must count once in the diagnostics"));

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Tests that the wall pass records the statistics its diagnostics report.
 *
 * `y+` cannot be recovered downstream, so it is formed where the wall distance is still
 * in hand. This checks that what is accumulated there is the same quantity the reported
 * column claims to be, and that a pass over no wall face records nothing rather than
 * recording zeros.
 */
static PetscErrorCode TestWallModelDiagnosticsRecordTheCorrectedCells(void)
{
    SimCtx      *simCtx = NULL;
    UserCtx     *user = NULL;
    PetscReal    kinematic_viscosity = 0.0;
    PetscReal    expected_y_plus = 0.0;
    const PetscReal distance_first = 0.5;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 6, 6, 6));
    simCtx->ren = 1000.0;
    simCtx->wall_roughness_height = 1.0e-16;
    kinematic_viscosity = 1.0 / simCtx->ren;
    PetscCall(SeedWallFrictionVelocityStorage(user));
    user->boundary_faces[BC_FACE_NEG_X].mathematical_type = WALL;
    PetscCall(SeedWallFunctionFixture(user, (Cmpnts){.x = 0.0, .y = 1.0, .z = 0.0}));

    /* Disabled: nothing is corrected, so nothing is recorded. */
    simCtx->wallfunction = 0;
    PetscCall(ApplyWallFunction(user));
    PetscCall(PicurvAssertBool((PetscBool)(user->wall_diagnostics.cells == 0),
                               "a disabled wall model must record no corrected cells"));

    simCtx->wallfunction = 1;
    PetscCall(ApplyWallFunction(user));
    PetscCall(PicurvAssertBool((PetscBool)(user->wall_diagnostics.cells > 0),
                               "an enabled wall model must record the cells it corrected"));

    /* One face, so the sums are one cell's values and y+ is exactly u_tau * y / nu.
       Reproducing it from the stored friction velocity is what makes a wrong distance
       or a wrong viscosity in the accumulation visible. */
    expected_y_plus = user->wall_diagnostics.friction_velocity_sum * distance_first /
                      kinematic_viscosity / (PetscReal)user->wall_diagnostics.cells;
    PetscCall(PicurvAssertRealNear(user->wall_diagnostics.y_plus_sum /
                                       (PetscReal)user->wall_diagnostics.cells,
                                   expected_y_plus, 1.0e-9,
                                   "y+ must be formed from the same distance the "
                                   "correction used"));
    PetscCall(PicurvAssertRealNear(user->wall_diagnostics.wall_distance_sum /
                                       (PetscReal)user->wall_diagnostics.cells,
                                   distance_first, 1.0e-9,
                                   "the recorded wall distance must be the first cell's"));
    PetscCall(PicurvAssertBool((PetscBool)(user->wall_diagnostics.friction_velocity_min <=
                                           user->wall_diagnostics.friction_velocity_max),
                               "the recorded extrema must bracket each other"));

    /* A second pass must describe that pass alone, not both. */
    {
        const PetscInt first_pass_cells = user->wall_diagnostics.cells;

        PetscCall(ApplyWallFunction(user));
        PetscCall(PicurvAssertBool((PetscBool)(user->wall_diagnostics.cells == first_pass_cells),
                                   "each pass must replace the previous pass's sample set"));
    }

    PetscCall(VecDestroy(&user->Friction_Velocity));
    PetscCall(VecDestroy(&user->lFriction_Velocity));
    PetscCall(VecDestroy(&user->Wall_Stress));
    PetscCall(VecDestroy(&user->lWall_Stress));
    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Checks each cell-centred field's dummy-cell rule, faces then edges.
 * @details Interior cells carry index-unique sentinels and every dummy cell starts
 *          poisoned, so a wrong offset or a missed face shows. Velocity dummies must put
 *          the face average on `Ubcs`; pressure and the particle scalar copy the adjacent
 *          cell (zero normal gradient); each edge dummy is the mean of its two face
 *          neighbours; and a field with no rule, or one that is not cell-centred, is refused.
 */
static PetscErrorCode TestDummyCellsFollowEachFieldsBoundaryRule(void)
{
    SimCtx       *simCtx = NULL;
    UserCtx      *user = NULL;
    const FieldId scalars[] = {FIELD_ID_P, FIELD_ID_PSI};

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 5, 6, 7));
    const DMDALocalInfo info = user->info;
    const PetscInt mx = info.mx, my = info.my, mz = info.mz;
    PetscCall(VecSet(user->Bcs.Ubcs, 0.0));
    {
        PetscReal ***p = NULL, ***psi = NULL;
        Cmpnts    ***ucat = NULL, ***ubcs = NULL;

        PetscCall(DMDAVecGetArray(user->da, user->P, &p));
        PetscCall(DMDAVecGetArray(user->da, user->Psi, &psi));
        PetscCall(DMDAVecGetArray(user->fda, user->Ucat, &ucat));
        PetscCall(DMDAVecGetArray(user->fda, user->Bcs.Ubcs, &ubcs));
        for (PetscInt k = info.zs; k < info.zs + info.zm; k++)
        for (PetscInt j = info.ys; j < info.ys + info.ym; j++)
        for (PetscInt i = info.xs; i < info.xs + info.xm; i++) {
            const PetscBool interior = (PetscBool)(i > 0 && i < mx - 1 && j > 0 && j < my - 1 && k > 0 && k < mz - 1);
            const PetscReal sentinel = 100.0 * k + 10.0 * j + i;

            p[k][j][i] = interior ? sentinel : -999.0;
            psi[k][j][i] = interior ? -sentinel : -999.0;
            ucat[k][j][i].x = interior ? sentinel : -999.0;
            ucat[k][j][i].y = interior ? 2.0 * sentinel : -999.0;
            ucat[k][j][i].z = interior ? 3.0 * sentinel : -999.0;
            ubcs[k][j][i] = (Cmpnts){1.0, 2.0, 3.0};
        }
        PetscCall(DMDAVecRestoreArray(user->fda, user->Bcs.Ubcs, &ubcs));
        PetscCall(DMDAVecRestoreArray(user->fda, user->Ucat, &ucat));
        PetscCall(DMDAVecRestoreArray(user->da, user->Psi, &psi));
        PetscCall(DMDAVecRestoreArray(user->da, user->P, &p));
    }

    PetscCall(UpdateDummyCells(user, FIELD_ID_UCAT));
    PetscCall(UpdateCornerNodes(user, FIELD_ID_UCAT));
    for (size_t n = 0; n < sizeof(scalars) / sizeof(scalars[0]); ++n) {
        PetscCall(UpdateDummyCells(user, scalars[n]));
        PetscCall(UpdateCornerNodes(user, scalars[n]));
    }

    for (size_t n = 0; n < sizeof(scalars) / sizeof(scalars[0]); ++n) {
        FieldView  view;
        PetscReal ***f = NULL;

        PetscCall(FieldGetView(user, scalars[n], &view));
        PetscCall(DMDAVecGetArrayRead(user->da, view.global_vec, &f));
        for (PetscInt k = 1; k < mz - 1; k++) for (PetscInt j = 1; j < my - 1; j++) {
            PetscCall(PicurvAssertRealNear(f[k][j][1], f[k][j][0], 0.0, "-x dummy copies the adjacent cell"));
            PetscCall(PicurvAssertRealNear(f[k][j][mx - 2], f[k][j][mx - 1], 0.0, "+x dummy copies the adjacent cell"));
        }
        for (PetscInt k = 1; k < mz - 1; k++) for (PetscInt i = 1; i < mx - 1; i++) {
            PetscCall(PicurvAssertRealNear(f[k][1][i], f[k][0][i], 0.0, "-y dummy copies the adjacent cell"));
            PetscCall(PicurvAssertRealNear(f[k][my - 2][i], f[k][my - 1][i], 0.0, "+y dummy copies the adjacent cell"));
        }
        for (PetscInt j = 1; j < my - 1; j++) for (PetscInt i = 1; i < mx - 1; i++) {
            PetscCall(PicurvAssertRealNear(f[1][j][i], f[0][j][i], 0.0, "-z dummy copies the adjacent cell"));
            PetscCall(PicurvAssertRealNear(f[mz - 2][j][i], f[mz - 1][j][i], 0.0, "+z dummy copies the adjacent cell"));
        }
        for (PetscInt j = 0; j < my; j++) {
            PetscCall(PicurvAssertRealNear(0.5 * (f[1][j][0] + f[0][j][1]), f[0][j][0], 0.0,
                                           "a (-z,-x) edge dummy is the mean of its face neighbours"));
        }
        PetscCall(PicurvAssertBool((PetscBool)(f[0][0][0] != -999.0 && f[mz - 1][my - 1][mx - 1] != -999.0),
                                   "corner dummies are written"));
        PetscCall(DMDAVecRestoreArrayRead(user->da, view.global_vec, &f));
    }
    {
        const Cmpnts ***ucat = NULL;

        PetscCall(DMDAVecGetArrayRead(user->fda, user->Ucat, &ucat));
        for (PetscInt k = 1; k < mz - 1; k++) for (PetscInt j = 1; j < my - 1; j++) {
            PetscCall(PicurvAssertRealNear(1.0, 0.5 * (ucat[k][j][0].x + ucat[k][j][1].x), 1.0e-12,
                                           "a velocity dummy puts the face average on Ubcs"));
            PetscCall(PicurvAssertRealNear(3.0, 0.5 * (ucat[k][j][mx - 1].z + ucat[k][j][mx - 2].z), 1.0e-12,
                                           "a velocity dummy puts the face average on Ubcs"));
        }
        PetscCall(DMDAVecRestoreArrayRead(user->fda, user->Ucat, &ucat));
    }

    {
        PetscErrorCode refused;

        PetscCall(PetscPushErrorHandler(PetscIgnoreErrorHandler, NULL));
        refused = UpdateDummyCells(user, FIELD_ID_CELL_TYPE);
        PetscCall(PetscPopErrorHandler());
        PetscCall(PicurvAssertIntEqual(PETSC_ERR_SUP, refused, "a field with no boundary rule is refused"));
        PetscCall(PetscPushErrorHandler(PetscIgnoreErrorHandler, NULL));
        refused = UpdateDummyCells(user, FIELD_ID_COORDINATES);
        PetscCall(PetscPopErrorHandler());
        PetscCall(PicurvAssertIntEqual(PETSC_ERR_ARG_WRONG, refused, "a field that is not cell-centred is refused"));
    }

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}

/**
 * @brief Runs the unit-boundaries PETSc test binary.
 */

int main(int argc, char **argv)
{
    PetscErrorCode ierr;
    const PicurvTestCase cases[] = {
        {"can-rank-service-face-matches-inlet-when-defined", TestCanRankServiceFaceMatchesInletWhenDefined},
        {"boundary-face-elements-partition-every-face", TestBoundaryFaceElementsPartitionEveryFace},
        {"boundary-condition-factory-assignments", TestBoundaryConditionFactoryAssignments},
        {"boundary-condition-factory-implemented-handler-matrix", TestBoundaryConditionFactoryImplementedHandlerMatrix},
        {"boundary-condition-factory-rejects-unsupported-handler", TestBoundaryConditionFactoryRejectsUnsupportedHandler},
        {"wall-no-slip-handler-face-matrix", TestWallNoSlipHandlerFaceMatrix},
        {"wall-free-slip-handler-face-matrix", TestWallFreeSlipHandlerFaceMatrix},
        {"wall-free-slip-curvilinear-normal", TestWallFreeSlipCurvilinearNormal},
        {"free-slip-wall-exerts-no-shear", TestFreeSlipWallExertsNoShear},
        {"dummy-cells-follow-each-fields-boundary-rule", TestDummyCellsFollowEachFieldsBoundaryRule},
        {"inlet-normal-source-behavior", TestInletNormalSourceBehavior},
        {"inlet-common-application-curvilinear-metric", TestInletCommonApplicationCurvilinearMetric},
        {"inlet-normal-source-face-matrix", TestInletNormalSourceFaceMatrix},
        {"inlet-parabolic-source-behavior", TestInletParabolicSourceBehavior},
        {"inlet-parabolic-source-face-matrix", TestInletParabolicSourceFaceMatrix},
        {"inlet-one-axis-source-uniform-along-the-other", TestInletOneAxisSourceIsUniformAlongTheOther},
        {"inlet-picslice-source-behavior", TestInletPicSliceSourceBehavior},
        {"inlet-source-adds-to-picslice", TestInletSourceAddsToPicSlice},
        {"inlet-source-follows-time-and-bulk-velocity", TestInletSourceFollowsTimeAndBulkVelocity},
        {"inlet-recording-of-cartesian-velocities", TestInletRecordingOfCartesianVelocities},
        {"inlet-flow-rate-and-face-radius", TestInletFlowRateAndFaceRadius},
        {"wall-moving-along-itself", TestWallMovingAlongItself},
        {"outlet-conservation-handler-behavior", TestOutletConservationHandlerBehavior},
        {"outlet-conservation-handler-face-matrix", TestOutletConservationHandlerFaceMatrix},
        {"outlet-conservation-backflow-clip", TestOutletConservationBackflowClip},
        {"outlet-conservation-clip-frozen-per-step", TestOutletConservationClipFrozenPerStep},
        {"boundary-pressure-csv-records-outlet-backflow-clip", TestBoundaryPressureCsvRecordsOutletBackflowClip},
        {"finalize-post-projection-cell-fields-non-periodic", TestFinalizePostProjectionCellFieldsNonPeriodic},
        {"enforce-rhs-bcs-matches-row-classification", TestEnforceRHSBoundaryConditionsMatchesRowClassification},
        {"apply-wall-function-matches-the-log-law", TestApplyWallFunctionMatchesTheLogLawItDispatches},
        {"apply-wall-function-skips-non-wall-faces", TestApplyWallFunctionSkipsNonWallFaces},
        {"apply-wall-function-skips-free-slip-walls", TestApplyWallFunctionSkipsFreeSlipWalls},
        {"wall-model-edge-cell-has-one-stress-per-wall", TestWallModelEdgeCellHasOneStressPerWall},
        {"wall-function-model-selector-chooses-the-law", TestWallFunctionModelSelectorChoosesTheLaw},
        {"wall-model-friction-velocity-responds-to-the-flow", TestWallModelFrictionVelocityRespondsToTheFlow},
        {"wall-friction-velocity-storage-matches-the-catalog", TestWallFrictionVelocityStorageMatchesTheCatalog},
        {"wall-model-diagnostics-record-the-corrected-cells", TestWallModelDiagnosticsRecordTheCorrectedCells},
    };

    ierr = PetscInitialize(&argc, &argv, NULL, "PICurv boundary tests");
    if (ierr) {
        return (int)ierr;
    }

    ierr = PicurvRunTests("unit-boundaries", cases, sizeof(cases) / sizeof(cases[0]));
    if (ierr) {
        PetscFinalize();
        return (int)ierr;
    }

    ierr = PetscFinalize();
    return (int)ierr;
}

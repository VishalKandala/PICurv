/**
 * @file test_vtk_io.c
 * @brief C unit tests for VTK output preparation and file writing helpers.
 */

#include "test_support.h"

#include "vtk_io.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
/**
 * @brief Checks a VTK file's appended-data offsets the way a reader follows them.
 * @details Reads the XML header up to the `_` that opens the appended data, then follows each
 *          declared `offset` in order: the offset must equal the end of the previous block, and the
 *          UInt64 byte count stored there must equal the expected size of that block. After the last
 *          block the file must hold the closing `</AppendedData>`.
 * @param path      File to check.
 * @param nblocks   Number of appended blocks the header must declare.
 * @param expected  Expected byte count of each block, in header order.
 */
static PetscErrorCode CheckAppendedOffsets(const char *path, PetscInt nblocks, const uint64_t *expected)
{
    char      header[8192], tail[32];
    FILE     *file = NULL;
    size_t    nread = 0;
    char     *cursor = NULL, *appended = NULL;
    long long data_start = 0, next = 0;
    PetscInt  found = 0;

    PetscFunctionBeginUser;
    file = fopen(path, "rb");
    PetscCheck(file != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Failed to open '%s'.", path);
    nread = fread(header, 1, sizeof(header) - 1, file);
    header[nread] = '\0';
    appended = strstr(header, "<AppendedData encoding=\"raw\">\n_");
    PetscCheck(appended != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "'%s' has no appended-data marker.", path);
    data_start = (long long)(appended - header) + (long long)strlen("<AppendedData encoding=\"raw\">\n_");
    *appended = '\0'; /* search offsets in the XML header only */
    for (cursor = strstr(header, "offset=\""); cursor; cursor = strstr(cursor + 1, "offset=\"")) {
        const long long declared = strtoll(cursor + strlen("offset=\""), NULL, 10);
        uint64_t        bytes = 0;

        PetscCheck(found < nblocks, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED, "'%s' declares more than %" PetscInt_FMT " blocks.", path, nblocks);
        PetscCheck(declared == next, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED,
                   "Block %" PetscInt_FMT " of '%s' declares offset %lld; the previous block ends at %lld.", found, path, declared, next);
        PetscCheck(fseeko(file, (off_t)(data_start + declared), SEEK_SET) == 0 && fread(&bytes, sizeof(bytes), 1, file) == 1,
                   PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "Could not read the byte count of block %" PetscInt_FMT " of '%s'.", found, path);
        PetscCheck(bytes == expected[found], PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED,
                   "Block %" PetscInt_FMT " of '%s' holds %llu bytes; expected %llu.", found, path,
                   (unsigned long long)bytes, (unsigned long long)expected[found]);
        next = declared + (long long)sizeof(bytes) + (long long)bytes;
        ++found;
    }
    PetscCheck(found == nblocks, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED,
               "'%s' declares %" PetscInt_FMT " blocks; expected %" PetscInt_FMT ".", path, found, nblocks);
    PetscCheck(fseeko(file, (off_t)(data_start + next), SEEK_SET) == 0, PETSC_COMM_SELF, PETSC_ERR_FILE_READ, "Seek past the data of '%s' failed.", path);
    nread = fread(tail, 1, sizeof(tail) - 1, file);
    tail[nread] = '\0';
    fclose(file);
    PetscCheck(strstr(tail, "</AppendedData>") != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_UNEXPECTED,
               "'%s' does not close its appended data where the last block ends.", path);
    PetscFunctionReturn(0);
}
/**
 * @brief Tests coordinate extraction with interior-grid subsampling.
 */

static PetscErrorCode TestPrepareOutputCoordinatesSubsamplesInteriorGrid(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscScalar *coords = NULL;
    PetscInt nx = 0, ny = 0, nz = 0, npoints = 0, local_start[3], local_size[3];
    PetscReal expected_last_coord = 0.0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    expected_last_coord = (PetscReal)(user->IM - 1) / (PetscReal)user->IM;

    PetscCall(PrepareOutputCoordinates(user, &coords, &nx, &ny, &nz, &npoints, local_start, local_size));
    PetscCall(PicurvAssertIntEqual(4, nx, "PrepareOutputCoordinates should output nx based on the production IM+1 DA"));
    PetscCall(PicurvAssertIntEqual(4, ny, "PrepareOutputCoordinates should output ny based on the production JM+1 DA"));
    PetscCall(PicurvAssertIntEqual(4, nz, "PrepareOutputCoordinates should output nz based on the production KM+1 DA"));
    PetscCall(PicurvAssertIntEqual(64, npoints, "PrepareOutputCoordinates should output the full physical-node lattice"));

    if (simCtx->size == 1) {
        PetscCall(PicurvAssertIntEqual(64, local_size[0] * local_size[1] * local_size[2],
                                       "One rank should hold the whole output grid"));
        PetscCall(PicurvAssertBool((PetscBool)(coords != NULL), "PrepareOutputCoordinates should allocate this rank's coordinates"));
        PetscCall(PicurvAssertRealNear(0.0, PetscRealPart(coords[0]), 1.0e-12, "First coordinate x should be 0"));
        PetscCall(PicurvAssertRealNear(0.0, PetscRealPart(coords[1]), 1.0e-12, "First coordinate y should be 0"));
        PetscCall(PicurvAssertRealNear(0.0, PetscRealPart(coords[2]), 1.0e-12, "First coordinate z should be 0"));

        PetscCall(PicurvAssertRealNear(expected_last_coord, PetscRealPart(coords[3 * (npoints - 1) + 0]), 1.0e-12, "Last output coordinate x should be the normalized physical-node domain end"));
        PetscCall(PicurvAssertRealNear(expected_last_coord, PetscRealPart(coords[3 * (npoints - 1) + 1]), 1.0e-12, "Last output coordinate y should be the normalized physical-node domain end"));
        PetscCall(PicurvAssertRealNear(expected_last_coord, PetscRealPart(coords[3 * (npoints - 1) + 2]), 1.0e-12, "Last output coordinate z should be the normalized physical-node domain end"));
    }
    PetscCall(PetscFree(coords));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests Eulerian scalar field extraction with subsampling.
 */

static PetscErrorCode TestPrepareOutputEulerianFieldDataSubsamplesScalar(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PetscScalar *field_out = NULL;
    PetscInt start = 0, end = 0;

    PetscFunctionBeginUser;
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));

    PetscCall(VecGetOwnershipRange(user->P_nodal, &start, &end));
    for (PetscInt idx = start; idx < end; ++idx) {
        PetscCall(VecSetValue(user->P_nodal, idx, (PetscScalar)idx, INSERT_VALUES));
    }
    PetscCall(VecAssemblyBegin(user->P_nodal));
    PetscCall(VecAssemblyEnd(user->P_nodal));

    PetscCall(PrepareOutputEulerianFieldData(user, user->P_nodal, 1, &field_out));
    if (simCtx->size == 1) {
        PetscCall(PicurvAssertBool((PetscBool)(field_out != NULL),
                                   "PrepareOutputEulerianFieldData should allocate this rank's data"));
        PetscCall(PicurvAssertRealNear(0.0, PetscRealPart(field_out[0]), 1.0e-12, "Subsampled first value should map to source index 0"));
        PetscCall(PicurvAssertRealNear(93.0, PetscRealPart(field_out[63]), 1.0e-12,
                                       "Subsampled last value should map to source index (3,3,3)=93 in the production-sized DA"));
    }
    PetscCall(PetscFree(field_out));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests particle-data extraction with output subsampling.
 */

static PetscErrorCode TestPrepareOutputParticleDataSubsampling(void)
{
    SimCtx *simCtx = NULL;
    UserCtx *user = NULL;
    PostProcessParams pps;
    VTKMetaData meta;
    PetscInt n_total = 0;
    PetscReal (*position)[3] = NULL;
    PetscReal (*velocity)[3] = NULL;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&pps, sizeof(pps)));
    PetscCall(PetscMemzero(&meta, sizeof(meta)));
    PetscCall(PicurvCreateMinimalContexts(&simCtx, &user, 4, 4, 4));
    PetscCall(PicurvCreateSwarmPair(user, 5, "ske"));

    pps.particle_output_freq = 2;
    PetscCall(PetscStrncpy(pps.particle_fields, "position,velocity", sizeof(pps.particle_fields)));

    PetscCall(DMSwarmGetField(user->swarm, "position", NULL, NULL, (void *)&position));
    PetscCall(DMSwarmGetField(user->swarm, "velocity", NULL, NULL, (void *)&velocity));
    for (PetscInt p = 0; p < 5; ++p) {
        position[p][0] = (PetscReal)p;
        position[p][1] = 0.0;
        position[p][2] = 0.0;
        velocity[p][0] = 10.0 + (PetscReal)p;
        velocity[p][1] = 20.0 + (PetscReal)p;
        velocity[p][2] = 30.0 + (PetscReal)p;
    }
    PetscCall(DMSwarmRestoreField(user->swarm, "position", NULL, NULL, (void *)&position));
    PetscCall(DMSwarmRestoreField(user->swarm, "velocity", NULL, NULL, (void *)&velocity));

    PetscCall(PrepareOutputParticleData(user, &pps, &meta, &n_total));
    if (simCtx->size == 1) {
        PetscCall(PicurvAssertIntEqual(5, n_total, "PrepareOutputParticleData should report total particles before subsampling"));
        PetscCall(PicurvAssertIntEqual(3, meta.npoints, "Stride-2 subsampling over 5 particles should keep 3 output particles"));
        PetscCall(PicurvAssertIntEqual(VTK_POLYDATA, meta.fileType, "Particle output metadata should be PolyData"));
        PetscCall(PicurvAssertIntEqual(1, meta.num_point_data_fields, "Velocity field should be exported as one point-data field"));
        PetscCall(PicurvAssertBool((PetscBool)(strcmp(meta.point_data_fields[0].name, "velocity") == 0),
                                   "Particle field name should propagate to VTK metadata"));

        PetscCall(PicurvAssertRealNear(0.0, PetscRealPart(meta.coords[0]), 1.0e-12, "First exported particle should be index 0"));
        PetscCall(PicurvAssertRealNear(2.0, PetscRealPart(meta.coords[3]), 1.0e-12, "Second exported particle should be index 2"));
        PetscCall(PicurvAssertRealNear(4.0, PetscRealPart(meta.coords[6]), 1.0e-12, "Third exported particle should be index 4"));
    }
    PetscCall(PetscFree(meta.coords));
    for (PetscInt f = 0; f < meta.num_point_data_fields; ++f) {
        PetscCall(PetscFree(meta.point_data_fields[f].data));
    }
    PetscCall(PetscFree(meta.connectivity));
    PetscCall(PetscFree(meta.offsets));

    PetscCall(PicurvDestroyMinimalContexts(&simCtx, &user));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests structured-grid VTK file creation from assembled metadata.
 */

static PetscErrorCode TestCreateVTKFileFromMetadataWritesStructuredGrid(void)
{
    char tmpdir[PETSC_MAX_PATH_LEN];
    char vtk_path[PETSC_MAX_PATH_LEN];
    VTKMetaData meta;
    FILE *file = NULL;
    char probe[512];
    size_t nread = 0;

    PetscFunctionBeginUser;
    PetscCall(PetscMemzero(&meta, sizeof(meta)));
    PetscCall(PicurvMakeTempDir(tmpdir, sizeof(tmpdir)));
    PetscCall(PetscSNPrintf(vtk_path, sizeof(vtk_path), "%s/field_00001.vts", tmpdir));

    meta.fileType = VTK_STRUCTURED;
    meta.mx = 2;
    meta.my = 2;
    meta.mz = 2;
    meta.npoints = 8;
    meta.local_size[0] = meta.local_size[1] = meta.local_size[2] = 2; /* one rank holds the whole grid */
    meta.num_point_data_fields = 1;

    PetscCall(PetscMalloc1(3 * meta.npoints, &meta.coords));
    PetscCall(PetscMalloc1(meta.npoints, &meta.point_data_fields[0].data));
    PetscCall(PetscStrncpy(meta.point_data_fields[0].name, "P_nodal", sizeof(meta.point_data_fields[0].name)));
    meta.point_data_fields[0].num_components = 1;

    for (PetscInt p = 0; p < meta.npoints; ++p) {
        meta.coords[3 * p + 0] = (PetscScalar)(p % 2);
        meta.coords[3 * p + 1] = (PetscScalar)((p / 2) % 2);
        meta.coords[3 * p + 2] = (PetscScalar)(p / 4);
        meta.point_data_fields[0].data[p] = (PetscScalar)p;
    }

    PetscCall(CreateVTKFileFromMetadata(vtk_path, &meta, PETSC_COMM_WORLD));
    PetscCall(PicurvAssertFileExists(vtk_path, "CreateVTKFileFromMetadata should emit a .vts file"));

    file = fopen(vtk_path, "rb");
    PetscCheck(file != NULL, PETSC_COMM_SELF, PETSC_ERR_FILE_OPEN, "Failed to open generated VTK file '%s'.", vtk_path);
    nread = fread(probe, 1, sizeof(probe) - 1, file);
    fclose(file);
    probe[nread] = '\0';
    PetscCall(PicurvAssertBool((PetscBool)(strstr(probe, "StructuredGrid") != NULL),
                               "Generated VTK header should declare StructuredGrid type"));
    {
        const uint64_t expected[2] = {3 * 8 * sizeof(PetscScalar), 8 * sizeof(PetscScalar)};
        PetscCall(CheckAppendedOffsets(vtk_path, 2, expected));
    }

    PetscCall(PetscFree(meta.coords));
    PetscCall(PetscFree(meta.point_data_fields[0].data));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that polydata appended-data offsets past 2 GiB are written exactly.
 * @details Offsets past 2^31 - 1 wrapped in 32-bit-index builds and readers found no data (#47).
 *          The file declares 1e8 points while this rank holds none, so only the header, the byte
 *          counts and the footer are written: the file is sparse, a few kilobytes on disk, while its
 *          appended data run to 4.0e9 B (32-bit PetscInt) or 4.8e9 B (64-bit).
 */
static PetscErrorCode TestCreateVTKFileFromMetadataPolydataOffsetsPast2GiB(void)
{
    char           tmpdir[PETSC_MAX_PATH_LEN], path[PETSC_MAX_PATH_LEN];
    VTKMetaData    meta;
    const uint64_t n = 100000000ULL, scalar = sizeof(PetscScalar), index = sizeof(PetscInt);
    const uint64_t expected[4] = {3 * n * scalar, n * scalar, n * index, n * index}; /* Position, Psi, connectivity, offsets */

    PetscFunctionBeginUser;
    PetscCall(PicurvMakeTempDir(tmpdir, sizeof(tmpdir)));
    PetscCall(PetscMemzero(&meta, sizeof(meta)));
    meta.fileType = VTK_POLYDATA;
    meta.npoints = (PetscInt)n;
    meta.num_point_data_fields = 1;
    meta.point_data_fields[0].num_components = 1;
    PetscCall(PetscStrncpy(meta.point_data_fields[0].name, "Psi", sizeof(meta.point_data_fields[0].name)));
    PetscCall(PetscSNPrintf(path, sizeof(path), "%s/Particle_large.vtp", tmpdir));
    PetscCall(CreateVTKFileFromMetadata(path, &meta, PETSC_COMM_WORLD));
    PetscCall(CheckAppendedOffsets(path, 4, expected));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}
/**
 * @brief Tests that structured-grid appended-data offsets past 2 GiB are written exactly.
 * @details As the polydata case (#47): a sparse file declaring a 1000 x 1000 x 100 grid with one
 *          three-component field, whose appended data run to 4.8e9 B.
 */
static PetscErrorCode TestCreateVTKFileFromMetadataStructuredOffsetsPast2GiB(void)
{
    char           tmpdir[PETSC_MAX_PATH_LEN], path[PETSC_MAX_PATH_LEN];
    VTKMetaData    meta;
    const uint64_t n = 100000000ULL, scalar = sizeof(PetscScalar);
    const uint64_t expected[2] = {3 * n * scalar, 3 * n * scalar}; /* Position, Ucat_nodal */

    PetscFunctionBeginUser;
    PetscCall(PicurvMakeTempDir(tmpdir, sizeof(tmpdir)));
    PetscCall(PetscMemzero(&meta, sizeof(meta)));
    meta.fileType = VTK_STRUCTURED;
    meta.mx = 1000; meta.my = 1000; meta.mz = 100;
    meta.npoints = (PetscInt)n;
    meta.num_point_data_fields = 1;
    meta.point_data_fields[0].num_components = 3;
    PetscCall(PetscStrncpy(meta.point_data_fields[0].name, "Ucat_nodal", sizeof(meta.point_data_fields[0].name)));
    PetscCall(PetscSNPrintf(path, sizeof(path), "%s/Eulerian_large.vts", tmpdir));
    PetscCall(CreateVTKFileFromMetadata(path, &meta, PETSC_COMM_WORLD));
    PetscCall(CheckAppendedOffsets(path, 2, expected));
    PetscCall(PicurvRemoveTempDir(tmpdir));
    PetscFunctionReturn(0);
}
/**
 * @brief Runs the unit-post-vtk PETSc test binary.
 */

int main(int argc, char **argv)
{
    PetscErrorCode ierr;
    const PicurvTestCase cases[] = {
        {"prepare-output-coordinates-subsamples-interior-grid", TestPrepareOutputCoordinatesSubsamplesInteriorGrid},
        {"prepare-output-eulerian-field-data-subsamples-scalar", TestPrepareOutputEulerianFieldDataSubsamplesScalar},
        {"prepare-output-particle-data-subsampling", TestPrepareOutputParticleDataSubsampling},
        {"create-vtk-file-from-metadata-writes-structured-grid", TestCreateVTKFileFromMetadataWritesStructuredGrid},
        {"create-vtk-file-from-metadata-polydata-offsets-past-2gib", TestCreateVTKFileFromMetadataPolydataOffsetsPast2GiB},
        {"create-vtk-file-from-metadata-structured-offsets-past-2gib", TestCreateVTKFileFromMetadataStructuredOffsetsPast2GiB},
    };

    ierr = PetscInitialize(&argc, &argv, NULL, "PICurv VTK I/O tests");
    if (ierr) {
        return (int)ierr;
    }

    ierr = PicurvRunTests("unit-post-vtk", cases, sizeof(cases) / sizeof(cases[0]));
    if (ierr) {
        PetscFinalize();
        return (int)ierr;
    }

    ierr = PetscFinalize();
    return (int)ierr;
}

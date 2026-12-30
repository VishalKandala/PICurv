@page 56_Field_Identity_and_Layout_Catalog Field Identity and Layout Catalog

@anchor _Field_Identity_and_Layout_Catalog

This page documents the first field-infrastructure phase: separate typed identity
and metadata catalogs for persistent Eulerian and solver-particle fields. The
catalogs remove repeated field-name dispatch from ghost updates, periodic
synchronization, field diagnostics, initialization, and Eulerian/particle
coupling without changing vector creation, numerical stencil/repair algorithms,
checkpoint formats, runtime configuration, or postprocessing recipe syntax.

@tableofcontents

@section p56_scope_sec 1. Implemented Scope

The catalog provides:

- `FieldId`, a compile-time identity for each field formerly recognized by
  @ref UpdateLocalGhosts;
- `FieldDescriptor`, immutable metadata describing name, aliases, degree of
  freedom, DM family, grid layout, ghost-repair class, availability conditions,
  capabilities, and the existing `UserCtx` vector binding;
- `FieldView`, a non-owning runtime view of an already-created DM/global/local
  vector tuple;
- @ref FieldIdFromName for resolving text at a true name-ingress boundary;
- @ref FieldGetDescriptor and @ref FieldGetView for shared consumers; and
- typed ghost-update, periodic-synchronization, initial-condition, and field
  diagnostic interfaces used by compiled callers.

The Eulerian catalog covers the 38 persistent fields supported by the previous
ghost dispatcher. The separate particle catalog covers the ten persistent
DMSwarm fields used by the solver, including PETSc-managed particle ID and rank
fields. Adding a field to a supported operation now requires metadata and a typed
call site rather than another string branch.

@section p56_lifecycle_sec 2. Identity and Storage Lifecycle

Field IDs are not assigned after PETSc vector creation. They are enum constants
known when the program is compiled. Storage is still created by the existing
setup lifecycle:

```text
program compiled
    -> FieldId values and immutable descriptors already exist
CreateSimulationContext
    -> runtime configuration is parsed as before
InitializeAllGridDMs
    -> da/fda and their actual periodic boundary topology are created as before
CreateAndInitializeAllVectors
    -> existing explicit UserCtx Vec creation remains unchanged
FieldGetView(user, id)
    -> resolves that existing DM and Vec pair; creates nothing
UpdateLocalGhosts(user, id)
    -> performs the existing scatter and periodic normal-face repair
FinalizeSimulation
    -> existing explicit destruction remains unchanged
```

Particle identities are likewise compile-time constants. During
@ref RegisterParticleFields, PICurv-owned descriptors drive the existing
DMSwarm registration helper; PETSc-owned `DMSwarm_pid` and `DMSwarm_rank`
descriptors are recorded but deliberately not re-registered. Particle IDs do
not depend on particle allocation order or on the number of local particles.

This separation is deliberate. `FieldId` identifies a concept, while
`FieldView` reports whether that concept has storage in a particular `UserCtx`.
Optional fields remain valid catalog entries even when their runtime conditions
are disabled; asking for their view then returns a wrong-state error instead of
silently dereferencing a null PETSc object.

@section p56_descriptor_sec 3. Descriptor Contract

Each @ref FieldDescriptor records:

| Member | Meaning |
| --- | --- |
| `id` | Typed identity used by compiled consumers |
| `canonical_name` | Stable printable/configuration-facing name |
| `alias_1`, `alias_2` | Existing accepted names resolved only at ingress |
| `dof` | PETSc degrees of freedom per DMDA entry: 1, 2, or 3 |
| `dm_kind` | `da`, `fda`, `fda2`, or PETSc coordinate storage |
| `layout` | node, shifted cell, I/J/K face, or component-staggered |
| `sync_class` | normal-face repair policy after global-to-local scatter |
| `availability` | setup conditions under which storage may exist |
| `capabilities` | operations for which the field is registered |
| vector offsets | binding to the existing global/local `UserCtx` members |

The availability flags describe requirements; they do not replace runtime state
validation. @ref FieldGetView always checks the actual DM and vector handles.

`ParticleFieldDescriptor` is separate because DMSwarm fields have a different
contract: canonical PETSc name, component count, `PetscDataType`, registration
owner, default initialization value, supported operations, and an optional
Eulerian scatter target. In particular, particle `Psi` maps explicitly to
Eulerian `FIELD_ID_PSI`, and particle `velocity` to `FIELD_ID_UCAT`; no name
coincidence is used to infer that bridge. The runtime scatter averages only `Psi`.
The target also fixes the layout and output names of a particle field's cell
ensemble statistics (@ref p10_ensembles_sub). An Eulerian field whose value is only a
measurement where its cell holds particles carries
`FIELD_CAPABILITY_PARTICLE_SAMPLED`; `Psi` does, and statistics measure it over the
occupied states (@ref p58_update_sub).

The registered aliases are retained because current diagnostic and boundary
surfaces use them: `Eddy Viscosity` for `Nu_t`, `Cs` for `CS`,
`Friction Velocity` for `Utau`, `Wall Shear Stress` for `WallStress`,
`Center-Coordinates` for `Cent`, and the `X/Y/Z-Face-Centers` names for
`Centx/Centy/Centz`. Aliases do not create additional field identities.
`Nvert` for `CellType` names a saved payload: a checkpoint that holds the cell types as
`Nvert.dat` is read by the solver and the post-processor, and `monitor.yml` takes only `CellType`.

`Utau` and `WallStress` exist only while a wall model is active, and neither is restored
on restart: the first boundary pass of a restarted run recomputes both from the restored
velocity field. `Utau` is written to checkpoints so postprocessing can read it; it holds, at
each first cell beside a wall, the RMS of the friction velocity over that cell's wall faces.
`WallStress` is not written at all, being rebuilt by every wall pass within a step; it is a
vector per wall-face element, kept in the dummy cell of that element's face, so the two faces
of an edge cell never share a slot.

`SurfaceDistance` exists only on the finest level of a case with `immersed_bodies`. Setup
rebuilds it from the surfaces, so it is not checkpointed; the dummy cells of a non-periodic axis hold 0.

`InflowFluctuation` exists only when an inlet has `fluctuations` (`-inflow_fluctuations`). It holds
each such inlet's digital-filter state in the inlet's dummy plane and is written to checkpoints and
restored, so a restart continues the filter (@ref p44_cap_prescribed_velocity).

@warning `CS` stores the LES model coefficient `C`, the factor multiplying
`Delta^2 |S|` in the eddy viscosity. In the classical notation that is `Cs^2`, not
`Cs`, and under `clipping.mode: none` it is signed, because a negative coefficient is
backscatter. Its `Cs` alias is a display name inherited from the diagnostic surfaces,
not a statement about the stored quantity; readers wanting `Cs` itself should take the
signed square root, which is what @ref p72_diagnostics_sec reports. The field carries
`FIELD_AVAILABILITY_LES_DYNAMIC` and therefore exists only for
@ref p07_cap_les_dynamic_smagorinsky "dynamic_smagorinsky"; the constant model reads
its coefficient from configuration and allocates no field.

@section p56_layout_sec 4. Layout, Boundaries, and Ghost Values

The catalog's topology is based on the solver's shifted/staggered architecture,
not just PETSc's owned-versus-ghosted partition.

| Catalog layout | Physical interpretation | Logical boundary convention |
| --- | --- | --- |
| `FIELD_LAYOUT_NODE_CENTERED` | grid nodes | direct indices; the extra high-side slot is not a physical node |
| `FIELD_LAYOUT_CELL_CENTERED` | cell-centered value | physical values occupy shifted indices `1..N-1`; indices `0` and `N` are boundary/dummy locations |
| `FIELD_LAYOUT_I_FACE` | one I-face family | node-like in I, cell-like in J and K |
| `FIELD_LAYOUT_J_FACE` | one J-face family | node-like in J, cell-like in I and K |
| `FIELD_LAYOUT_K_FACE` | one K-face family | node-like in K, cell-like in I and J |
| `FIELD_LAYOUT_COMPONENT_STAGGERED` | `Ucont`-style packed vector | x/y/z components live on I/J/K faces respectively |

Therefore, a local vector may contain two different categories that must not be
confused:

1. PETSc/MPI halo entries created by DMDA decomposition; and
2. solver-layout boundary, dummy, or unused indices that exist even on one MPI
   rank.

@ref UpdateLocalGhosts still calls the established
`DMGlobalToLocalBegin/End` pair. It then uses `sync_class`, instead of a field
name, to select the existing normal-face repair for I-, J-, K-face, or packed
component-staggered storage. Standard shifted-cell fields retain the same PETSc
scatter behavior.

@section p56_periodic_sec 5. Periodicity

Periodicity does not create a second identity for a field. It changes the
runtime DM topology and which physical boundary repairs are active:

- `InitializeAllGridDMs` still constructs the actual periodic/nonperiodic DMDA;
- @ref FieldGetView resolves that actual DM from the supplied `UserCtx`;
- the existing boundary-face state still decides which normal-face repairs run;
- geometric translation and periodic duplicate-plane algorithms in
  `Boundaries.c` are unchanged.

The periodic cell, single-face-family, and component-staggered synchronizers now
accept `FieldId` arrays. Catalog capabilities reject a field routed to an
incompatible synchronizer before the unchanged numerical copy loop runs.
Coordinate-face translation is selected through
`FIELD_CAPABILITY_PERIODIC_GEOMETRY_SHIFT`, not a field-name comparison. No
string comparison remains in the periodic field dispatcher.

@section p56_inventory_sec 6. Catalog Inventory

The catalog groups fields by layout as follows:

- node-centered: `Coordinates`, `CellScalarAtCorner`, and `CellVectorAtCorner`;
- shifted cell-centered: `Ucat`, `P`, `Nu_t`, `CS`, `Utau`, `WallStress`, `InflowFluctuation`, `Diffusivity`,
  `DiffusivityGradient`, `CellType`, `SurfaceDistance`, `Aj`, `Cent`, `Phi`, `Psi`,
  `ParticleCount`, `PostScalar`,
  `PostVector`, `Qcrit`, `SearchCellSize`, `DualPlaneNormalI`, `DualPlaneNormalJ`,
  `DualPlaneNormalK`, `DualPlaneCentroidI`, `DualPlaneCentroidJ`, and `DualPlaneCentroidK`;
- component-staggered: `Ucont`, `Ucont_o`, and `Ucont_rm1`;
- I-face family: `Csi`, `Centx`, `ICsi`, `IEta`, `IZet`, `IAj`, `PlaneNormalI`, and `PlaneCentroidI`;
- J-face family: `Eta`, `Centy`, `JCsi`, `JEta`, `JZet`, `JAj`, `PlaneNormalJ`, and `PlaneCentroidJ`;
- K-face family: `Zet`, `Centz`, `KCsi`, `KEta`, `KZet`, `KAj`, `PlaneNormalK`, and `PlaneCentroidK`.

Four of those entries are staging workspaces rather than solver state, and none of
them is checkpointed. `CellScalarAtCorner` and `CellVectorAtCorner` hold the result
of writing cell-centered data onto grid corners, which is why they are node-centered
by construction; they are transient scratch rebuilt on every conversion. `PostScalar`
and `PostVector` stage a derived post-processing statistic, which is config-counted
and therefore has no compile-time offset of its own; staging it under a catalog
identity lets the existing ghost, nodal-average, and logging paths address it by name
instead of each growing a second, view-based entry point.
`Qcrit` is catalogued for the same reason: the post-processor computes it at cell
centres, and only a catalog identity lets `nodal_average` refresh its ghosts by name and
average it to nodes, since a `.vts` carries point data only.

The face-plane entries are the planes the particle search and cell-centre interpolation
test points against, built once by `MetricComputeFacePlanes()` (`src/Metric.c`) on the finest
level of a particle run and never checkpointed. Each face has one plane, shared by the cells
on either side: `PlaneNormal*` is its unit normal toward +i, +j or +k and `PlaneCentroid*` the
mean of its four vertices, and a zero normal marks a face with no plane. They differ from
`Csi` and `Centx` by construction: the normal has the direction of the same diagonal area
vector, (v3 - v1) x (v4 - v2), but is stored as a unit vector, and normals and centroids come
from the raw ghosted coordinates with no boundary extrapolation or seam shift. The diagonal
form uses all four vertices alike, so on a non-planar face both cells sharing it test against
the same plane. `SearchCellSize` is each
cell's mean edge length, which scales the search's on-face tolerance. The `DualPlane*` entries
are the same for the dual cells whose vertices are cell centres; they are filed as
cell-centred because index (i, j, k) holds the faces whose lower corner is the cell centre
`Cent[k][j][i]`, while the faces themselves lie between centres. Each rank computes its owned
planes into the global vectors and fills its ghosts by the ordinary `UpdateLocalGhosts()`, with
the sync class of each layout; `unit-mpi` checks that on a periodic, partitioned grid every plane
the search or interpolation can read equals the one built from that cell's own vertices.

The particle inventory is: `position`, `velocity`, `DMSwarm_CellID`, `weight`,
`Diffusivity`, `DiffusivityGradient`, `Psi`, `DMSwarm_location_status`,
`DMSwarm_pid`, and `DMSwarm_rank`. It is intentionally not mixed into
`FieldId`: particle fields are per-particle DMSwarm arrays, may be integer-valued,
and have no persistent `UserCtx` global/local Vec pair. Dynamic postprocessor
fields such as recipe-created `ske` or `disp` remain outside the persistent
solver-particle catalog.

@section p56_consumer_sec 7. Consumer Rules

Compiled code should pass IDs directly:

```c
PetscCall(UpdateLocalGhosts(user, FIELD_ID_UCAT));
PetscCall(ScatterParticleFieldToEulerField(user, PARTICLE_FIELD_ID_PSI, user->Psi));
```

Code that genuinely receives text should resolve it once at its ingress:

```c
FieldId field_id;
PetscCall(FieldIdFromName(requested_name, &field_id));
PetscCall(UpdateLocalGhosts(user, field_id));
```

Consumers must not cache a @ref FieldView beyond the lifetime or re-creation of
the corresponding `UserCtx` PETSc objects. A view is non-owning and must never be
destroyed independently.

PETSc's DMSwarm API itself remains name-based. Code at that API boundary obtains
the canonical text with @ref ParticleFieldName; this does not require assigning
particle fields an Eulerian `FieldId` or wrapping every PETSc access function.
Generic gather/restart/output helpers also remain name-based for dynamic
postprocessor fields, but query the registered `PetscDataType` from DMSwarm
instead of inferring integer width from a field-name comparison.

@section p56_nongoals_sec 8. Explicit Non-Goals

The catalog deliberately does not:

- alter `CreateAndInitializeAllVectors`, setup ordering, or teardown ordering;
- infer or create fields from their IDs;
- change physical, dummy, or halo index ranges;
- rewrite periodic transfer or boundary-condition numerical algorithms;
- change function log filtering, runtime monitoring cadence/output, or profiling;
- change solver/postprocessor input or output formats;
- add statistics accumulation, moments, profiles, bins, or derived turbulence
  calculations, which are built on the catalog rather than in it (see
  @ref 58_Field_Statistics);
- assign IDs to functions; or
- serialize raw enum values into checkpoint files.

Runtime configuration strings and postprocessing recipe keywords are true text
ingress and remain textual. Function identity/profiling is intentionally deferred
to a later specification; it is not conflated with field identity.

These boundaries prevent a common-infrastructure change from silently becoming
a numerical, monitoring, I/O, or statistics change.

@section p56_validation_sec 9. Regression Coverage

`make unit-setup` contains direct catalog tests for:

- completeness and canonical-name round trips for every `FieldId`;
- case-insensitive canonical and alias lookup;
- cell, single-face, and component-staggered metadata;
- binding to existing scalar, vector, and PETSc coordinate storage;
- rejection of unknown names and unavailable optional storage;
- typed scalar, vector, scalar-face, and component-staggered ghost scatters;
- particle-catalog completeness, aliases, PETSc data types, registration owner,
  and the particle-`Psi`/Eulerian-`Psi` bridge;
- typed periodic synchronization across cell, face-family, and packed staggered
  storage; and
- catalog-driven field diagnostics and Eulerian/particle interpolation/scatter.

Existing `unit-periodic`, MPI, postprocessing, and runtime smoke tests remain the
behavioral regressions for the unchanged numerical paths.

@section p56_related_sec 10. Related Pages

- **@ref 20_Grid_Cell_Architecture_Guide**
- **@ref p54_geometric_periodic "Periodic Boundaries and Driven Flows"**
- **@ref 13_Code_Architecture**
- **@ref 51_C_Test_Suite_Developer_Guide**
- **@ref 58_Field_Statistics**

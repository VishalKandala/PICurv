@page 61_Storage_Management_Guide Storage Management Guide

@anchor _Storage_Management_Guide

PICurv can protect, offload, find, verify, and restore standalone runs and sweep-study data through an `rclone` remote. The storage commands preserve PICurv's existing directory model: runs remain under `runs/`, studies remain under `studies/`, and numbered study members remain under `studies/<study_id>/cases/case_####/`.

The storage catalog supplies the memorable names. Keep generated directory identities unchanged and attach a human-readable `--label` and repeatable `--tag` values when archiving.

@tableofcontents

@section p61_model_sec 1. The Storage Model

PICurv creates two kinds of top-level artifacts:

- a standalone run at `runs/<case-title>_<timestamp>/`, and
- a sweep at `studies/<study-title>_<timestamp>/`, containing numbered run directories at `cases/case_0000`, `cases/case_0001`, and so on.

Storage operations use those existing paths as selectors. No second naming scheme is introduced:

```bash
picurv storage status --run-dir runs/channel_20260824-143000
picurv storage status --study-dir studies/grid_study_20260824-150000
picurv storage status --study-dir studies/grid_study_20260824-150000 \
  --case-id case_0007
```

Three kinds of thing can be archived, and they are separate artifacts on purpose:

- a **run** or **study member**, which owns checkpoints and derived output;
- a **study**, which owns its members' shared scheduling and aggregate results;
- a **workspace**, which owns editable configuration, the input catalog, and the
  published asset store — but not its runs and studies, which carry their own
  archives. Duplicating them inside a workspace archive would store the same bytes
  twice and blur which object owns what.

```bash
picurv storage protect --workspace .                    # config, catalog, assets
picurv storage protect --workspace . --include-inputs    # and user-supplied files
```

User-supplied files under `<workspace>/inputs/` are excluded unless asked for, and no
offload policy prunes them or the editable configuration: protecting a workspace is a
backup, not custody of the user's own data.

There are two archival actions:

- `protect` uploads and verifies an immutable archive but keeps every local file;
- `offload` performs the same upload and verification, then removes the verified heavy payload while keeping a small, useful local skeleton.

What remains after `offload` is selected by a semantic policy. `metadata-only`
retains configuration, scheduler metadata, logs, and the storage marker;
`restart-ready` also retains run inputs and the newest committed checkpoint;
`analysis-ready` retains analysis and visualization products in addition to what
`metadata-only` keeps, but no inputs or checkpoint. An explicit
`--keep-latest-checkpoint` can add the newest checkpoint to another policy. Whole-study
offload applies the same component classification inside each numbered member.

The policy, `--retain`, and `--drop` choose only what stays local; they never change
what is uploaded. A run or study archive always holds the whole artifact, checkpoints
included, and `restore` can later fetch selected checkpoints from it. Only a workspace
archive leaves anything out: its runs and studies, and `inputs/` unless asked for.

The local state shown by `status` and `summarize` is read from the artifact's local storage
marker, `.picurv-storage.json`, which `protect` and `offload` write after the archive verified
and `restore` writes for what it restored:

- `LOCAL`: no PICurv archive marker exists;
- `PROTECTED`: the marker names an archive that verified when it was made, and all local
  files remain; files written after it was made, such as new post output, are not in it
  until the next `protect` (an `offload` of a changed artifact archives it again before
  pruning);
- `COLD`: heavy local payload was pruned;
- `PARTIAL`: selected checkpoints were restored, but the complete archive is not local;
- `BUSY`: a known local stage or Slurm job is active;
- `BROKEN`: the local storage marker exists but is unreadable, or names no archive; this
  means the artifact claims a remote copy nobody can locate, not that data was lost.

The marker is not proof that the archive is still on the remote. `status --check-remote`
reads, on the profile's remote, the manifest and completion marker of each archive a marker
names, once per archive (chunk checksums are left to `verify`), and shows two more states:

- `MISSING`: the remote answered and holds no complete archive under that ID;
- `UNVERIFIED`: the remote could not be read, or the manifest is invalid.

It prints the reason for each and exits non-zero when any archive is not confirmed. In JSON
output every artifact whose marker names an archive carries `remote_check` with `state`
(`PRESENT`, `MISSING` or `UNVERIFIED`), `archive_id`, `remote`, and `detail`, and
`storage.state` keeps the marker's state. `BUSY` still takes precedence in the state column.
The remote checked is the selected profile's, as for `verify`, not the `remote` the marker
recorded, so an archive made through another profile can read as `MISSING` here; select that
profile with `--profile` or `--storage-config`. Check the remote, or run `verify`, before
pruning anything on the strength of a
`PROTECTED` or `COLD` marker:

```bash
picurv storage status --run-dir runs/channel_20260824-143000 --check-remote
```

@section p61_setup_sec 2. One-Time Setup

Install `rclone`, configure credentials with `rclone config`, and test the remote using `rclone` itself. PICurv never stores cloud passwords, tokens, or access keys. Its workspace file contains only a remote path and storage policy.

Google Drive allows several folders with one name. PICurv creates each archive folder once
before its parallel workers upload into it, so its own uploads leave one folder per name. A
Drive remote that already holds duplicate folders (`rclone dedupe list <remote:path>`
lists them) can be merged with `rclone dedupe --dedupe-mode merge <remote:path>`.

From the workspace root:

```bash
picurv storage setup \
  --remote labstore:picurv-data \
  --profile archive \
  --compression auto \
  --chunk-size-gib 8 \
  --workers 16 \
  --policy metadata-only
```

`--policy` is the same option `plan`, `protect` and `offload` take (`setup` also accepts
`--offload-policy`). This verifies remote access, creates the remote `objects/` directory if necessary, and writes `.picurv-storage.yml`:

```yaml
default_profile: archive
profiles:
  archive:
    remote: labstore:picurv-data
    compression: auto
    chunk_size_gib: 8.0
    workers: 16
    offload_policy: metadata-only
    keep_latest_checkpoint: false
```

PICurv finds `.picurv-storage.yml` by searching upward from the current directory. Use `--storage-config /path/to/storage.yml` to select another file. Multiple profiles can share one file; select one with `--profile`. A fast local scratch filesystem can be selected during setup with `--staging-directory`.

The upward search does not stop at the workspace boundary, so one configuration can
serve a whole directory of campaigns. Because `offload` uploads to the remote that file
names and then prunes local payload, every command that reads it says which file
answered, and warns when the answer came from above the workspace:

```text
[WARNING] That configuration is outside this workspace; it is shared with everything
          below /data/campaigns. Pass --storage-config to choose another, or run
          'picurv storage setup' here to give this workspace its own.
[INFO] Storage config : /data/campaigns/.picurv-storage.yml
[INFO] Storage profile: archive -> labstore:picurv-data
```

Sharing is supported; sharing you did not notice is what the warning is for.

`setup` resolves differently, because it writes. Run inside a workspace with no
configuration of its own, it creates one there rather than editing the shared file
above it — editing that file would re-point every other workspace under the same parent.
To change the shared configuration deliberately, name it: `picurv storage setup
--storage-config /data/campaigns/.picurv-storage.yml --remote ...`.

Use a dry run to see what setup would write without touching the file or remote:

```bash
picurv storage setup --remote labstore:picurv-data --dry-run
```

@section p61_daily_sec 3. Day-to-Day Playbooks

@subsection p61_finished_run 3.1 A Finished Run Is Large and Can Leave the Cluster

First inspect the local state and the exact archive plan:

```bash
picurv storage status --run-dir runs/channel_20260824-143000
picurv storage plan --run-dir runs/channel_20260824-143000
```

Then offload it with a name and catalog fields that will still make sense months later:

```bash
picurv storage offload \
  --run-dir runs/channel_20260824-143000 \
  --policy restart-ready \
  --label "pilot 64, stable baseline" \
  --tag campaign=pilot-64 \
  --tag mesh=64 \
  --tag status=accepted \
  --notes "Reference case for the pilot-64 series; see lab notebook page 12."
```

PICurv prints the archive ID. Save it in job notes if convenient, but the remote catalog also remains searchable. The original directory name does not need to be changed. `--label` and `--tag` are the searchable catalog fields; `--notes` is free text carried alongside the manifest and shown by `storage show`, for anything a label or tag is too terse to hold.

@subsection p61_keep_run 3.2 A Run Is Still Needed Locally

Protect it without pruning:

```bash
picurv storage protect \
  --run-dir runs/channel_20260824-143000 \
  --label "pilot 64, still processing"
```

This gives the run a verified remote copy while `--continue`, post-processing, and ordinary file access continue to use the full local tree.

When the run later becomes cold, `picurv storage offload` reuses that archive instead of
uploading the run again, as long as nothing in the run changed since it was protected
("Reusing verified archive ..."). An explicit `--compression` is honoured: an archive made
at another level is not reused for it, and a new one is created. Pass the same
`--compression` to `offload` as to `protect`, or none, to reuse.

@subsection p61_mixed_study 3.3 Only Some Cases in a Study Are Finished

Inspect all numbered members:

```bash
picurv storage status --study-dir studies/grid_study_20260824-150000
```

Offload selected members. Repeat `--case-id` to process several explicit cases, or pass
`--completed` to select every finished member (one holding a committed checkpoint, with
no run active on it) without naming them:

```bash
picurv storage offload \
  --study-dir studies/grid_study_20260824-150000 \
  --case-id case_0003 \
  --case-id case_0007 \
  --label "completed grid members" \
  --tag campaign=grid-study

picurv storage offload \
  --study-dir studies/grid_study_20260824-150000 \
  --completed \
  --label "completed grid members"
```

`--completed` is valid with `status`, `plan`, `protect`, and `offload`; it selects
members itself; combine it with `--case-id` and PICurv refuses the ambiguity.

Each member receives its own archive ID. Other members remain untouched and can continue running or processing. PICurv refuses study continuation while required members are cold; `sweep --continue --auto-fetch` restores them first instead of failing. `sweep --reaggregate` carries a cold member's previously aggregated values forward rather than refusing outright; `--auto-fetch` restores cold members first so they are re-measured like any other. Either way, intentionally archived data cannot be mistaken for missing or incomplete output.

When the entire study is finished, archive it as one artifact by omitting `--case-id`:

```bash
picurv storage offload \
  --study-dir studies/grid_study_20260824-150000 \
  --label "complete grid convergence campaign"
```

@subsection p61_small_large 3.4 Small and Very Large Artifacts

Choose compression per operation when the profile default is not appropriate:

```bash
# Small or already-compressed data: package without compression.
# PICurv checkpoints compress by about 30%, so this rarely pays for them.
picurv storage protect --run-dir runs/small_run --compression none

# Large data where transfer size matters more than compression time.
picurv storage offload --run-dir runs/large_run --compression maximum

# Lower CPU cost.
picurv storage offload --run-dir runs/medium_run --compression fast
```

The available compression policies are:

- `none`: uncompressed tar chunks;
- `fast`: gzip level 1;
- `balanced`: gzip level 6;
- `maximum`: xz level 9;
- `auto`: no compression below 256 MiB, balanced compression from 256 MiB through 20 GiB, and maximum compression at 20 GiB and above.

`--chunk-size-gib` is a transfer/staging target. PICurv places a file wholly in one chunk, so a single file larger than the target remains one larger chunk. Checkpoints are component-addressable, which enables selective restore.

Compression and restore are CPU-aware. `fast` and `balanced` use `pigz -p <workers>`
when installed; `maximum` uses `xz -T <workers>`. When native parallel compressors are
unavailable, PICurv uses Python codecs and parallelizes independent chunks. Restore
downloads, verifies, and extracts independent chunks concurrently. Set the reusable
profile default with `storage setup --workers N`, or override an operation with
`--workers N`. The plan reports the selected worker count, a broad compressed-size
range, retained local bytes, and bytes eligible for pruning.

@section p61_restore_sec 4. Finding and Restoring Old Data

@subsection p61_restore_skeleton 4.1 The Cold Local Skeleton Still Exists

The local marker knows the archive ID, so a full restore can use the familiar directory:

```bash
picurv storage restore --run-dir runs/channel_20260824-143000
```

For one individually archived study member:

```bash
picurv storage restore \
  --study-dir studies/grid_study_20260824-150000 \
  --case-id case_0007
```

A whole-study archive is restored with `--study-dir` and no case selector.

Restoring into the artifact's own directory downloads only what it does not already hold:
components kept by the offload policy or restored earlier are skipped and listed as
"Already local, not downloaded again". `--force` downloads everything.

@subsection p61_restore_deleted 4.2 Every Local Directory Was Deleted

The catalog lives on the remote and does not depend on local marker files:

```bash
picurv storage list --search "pilot 64"
picurv storage show --archive-id 0123456789abcdef0123456789abcdef
picurv storage verify --archive-id 0123456789abcdef0123456789abcdef
```

Restore to the original absolute path recorded in the manifest:

```bash
picurv storage restore \
  --archive-id 0123456789abcdef0123456789abcdef
```

Or choose a new location:

```bash
picurv storage restore \
  --archive-id 0123456789abcdef0123456789abcdef \
  --to /cluster/new-workspace/runs/pilot-64-restored
```

When an individually archived study member is restored after the entire study was deleted, its archive also recreates the small parent study context, including `study.yml`, `study_manifest.json`, and `<run.scheduler>/case_index.tsv` when those files were present at archive time.

An alternate-location restore conservatively replaces the old run/study prefix in known generated text files (`.control`, `.run`, `.sbatch`, JSON, TSV, and YAML), matching only whole path components. Asset objects (`assets/objects/`) and committed checkpoint bundles are never rewritten: their contents are checked against recorded digests, and the paths they carry are provenance. A run or study moved by hand gets the same rewrite the next time PICurv opens it (see @ref p52_scope_move_sub). Inspect regenerated scheduler scripts and any user-authored absolute paths before submitting on a different cluster. Remote archive bytes remain unchanged.

@subsection p61_restore_checkpoint 4.3 Only Particular Checkpoints Are Needed

Use repeatable checkpoint selectors to avoid downloading unrelated bulk output:

```bash
picurv storage restore \
  --archive-id 0123456789abcdef0123456789abcdef \
  --checkpoint 500 \
  --checkpoint 600
```

A range of steps is one `--checkpoint-range START:END[:STRIDE]`, also repeatable and
inclusive (also accepted as `--checkpoints`).

The result is `PARTIAL`. Restart and continuation proceed when their required checkpoint is present. Post-processing proceeds when the checkpoint of every requested step whose output is missing or stale is present; a step whose output is up to date is not read. Otherwise PICurv prints the exact selective or full restore command to run. The command
names only steps the archive holds: a requested step the run never committed cannot be
restored, and post-processing reports it as without a committed checkpoint instead. An
archive ID with no manifest on the remote is reported as missing, with a pointer to
`picurv storage list`.

`--force` permits a restore to merge into an existing directory that is not already the matching cold artifact. Because matching archived files can be replaced, use it only after inspecting the destination. Prefer a new `--to` path for recovery experiments.

@subsection p61_restore_component 4.4 Only One Semantic Component Is Needed

Use repeatable `--component` selectors when post-processing or inspection needs less
than the complete archive:

```bash
picurv storage restore --archive-id <id> --component analysis --component visualization
picurv storage restore --archive-id <id> --component inputs
```

Valid components are `inputs`, `raw-output`, `analysis`, `visualization`, `logs`,
`assets`, `unclassified`, `workspace-config`, and `workspace-inputs`; checkpoint steps
use `--checkpoint`. The last three exist for a workspace archive's own components and a
run archive's unrecognized files; metadata (a run/study-case archive's own identity, or
`workspace-config` for a workspace archive) is always restored with a partial selection
so identity and config evidence remain available regardless of what else was selected.

Archived run manifests also catalog the exact reusable assets in
`inputs/assets.lock.yml`. If the workspace's shared `assets/objects/` directory was
deleted, `picurv run --fetch-missing ...` searches remote manifests by provider-spec
hash, retrieves only the archived inputs component, verifies checksums, reconstructs
the immutable objects, and then binds the current case's asset set. If no matching
remote object exists, normal run behavior builds it; combine `--fetch-missing` with
`--require-precomputed` to refuse rebuilding.

@subsection p61_prune_assets 4.5 Reclaiming a Shared Asset

Offloading a run does not remove the workspace assets it used, because another run may
still need them. Once nothing local does, and a workspace archive has been verified,
the local copies can go:

```bash
picurv storage prune --workspace . --assets --unused-locally --dry-run
```

Both selectors are required: `prune` removes nothing else, and it says what it decided
before it decides it. A removal the filesystem refuses is reported with its error and the
command exits non-zero, rather than being counted as removed.

`prune` acts on local copies only; nothing in `picurv storage` deletes from the remote.
`storage restore --run-dir` restores a run's own copies of its inputs, not the workspace's
shared objects. A pruned object comes back when a run is staged with `--fetch-missing`, or
from the workspace archive (`storage restore --archive-id <workspace archive> --component assets`).
Verify a workspace's own archive with `picurv storage verify --workspace .`.

```text
8df21abc0e4f1a92  grids
  referenced by remote runs       2
  referenced by active local runs 0
  remote protection               verified
  local removal                   safe
```

A run that is itself cold still *references* its assets — that is what keeps the remote
copy alive — but it no longer keeps the local one. An asset with any active local
reference, or without a verified remote copy, is reported as blocked and left alone.

@subsection p61_recover_workspace 4.6 Recovering From Complete Local Loss

Nothing needs to be remembered but the workspace name:

```bash
picurv storage setup --remote <remote>
picurv storage list --workspace-label pilot64
picurv storage restore --workspace-id pilot64 --to pilot64
```

That returns the editable configuration, the input catalog, and the asset store. Runs
and studies are restored individually from the same catalog, by id or by label.

@section p61_safety_sec 5. Verification and Failure Safety

PICurv uses this order for both `protect` and `offload`:

1. inventory the selected artifact without following symlinks;
2. reject known unsafe activity;
3. package bounded component chunks in a temporary staging directory, deleting each
   local chunk after its verified upload so staging does not grow to archive size;
4. upload each chunk with `rclone` and compare its remote SHA-256 with the local SHA-256;
5. upload a versioned manifest;
6. publish a `COMPLETE` marker bound to that manifest;
7. write the local storage marker;
8. for `offload` only, prune the verified heavy payload.

If packaging, transfer, or verification fails, local payload is not pruned. Incomplete remote objects have no valid completion marker and are ignored by `storage list`, and the payload that did land is reused by the next attempt rather than re-sent.

Archival/offload is refused when PICurv sees:

- an incomplete checkpoint directory;
- an active solver or post-processing lock;
- an active recorded Slurm job;
- recorded Slurm job IDs whose state cannot be checked because `squeue` is unavailable or failed;
- another storage operation on the same artifact; or
- not enough free space where PICurv is about to stage bytes on disk.

Restore and offload both check available free space at the staging or destination
directory before writing anything, using an estimate for what that operation holds on
disk at once. This catches a filesystem that is already too small before a transfer
starts, not partway through it. It cannot catch a filesystem that fills from something
else running concurrently.

Use `storage plan` immediately before a real operation. Do not archive while an external process that PICurv cannot observe is modifying files.

Symlinks are stored as links and are never followed to pull unrelated data into an
archive. Explicit external input references are reported by `plan` and recorded in the
manifest, but are not copied automatically. Protect or restore those dependencies
separately.

Verify an archive again at any time:

```bash
picurv storage verify --archive-id 0123456789abcdef0123456789abcdef
```

@section p61_cli_integration_sec 6. Interaction With Existing Commands

The storage layer is additive and remains in the Python conductor. It does not change checkpoint bytes, numerical methods, or the C solver/postprocessor interfaces.

- `restart --from` behavior is represented by `picurv run --solve --restart-from ...`. A cold source is refused unless its requested start checkpoint has been restored.
- `run --solve --continue --run-dir ...` follows the same checkpoint rule.
- `run --post-process` accepts a partial restore only when every checkpoint it must process is local. Steps whose output is up to date are excluded, so a window that is already complete is reported as complete without a restore. Spectra follow the same rule.
- `submit` refuses a cold run and refuses a study with cold members. Existing staged scripts and scheduler metadata are retained during offload.
- `sweep --continue` refuses cold members instead of interpreting pruned checkpoints as incomplete cases; `--auto-fetch` restores them first instead of failing (see @ref p61_mixed_study).
- `sweep --reaggregate` carries a cold member's previously aggregated values forward instead of refusing; `--auto-fetch` restores cold members first so they are re-measured like any other (see @ref p61_mixed_study).
- `summarize` remains usable from retained logs and displays the storage state, archive ID, and label. A requested summary that depends on pruned files can still report that those particular data are unavailable.
- `validate` checks YAML contracts and the optional workspace release requirement; it
  does not need bulk checkpoint payload.
- `cancel` continues to use retained scheduler metadata. Active Slurm jobs also prevent archival/offload in the first place.

Run creation snapshots initial YAML under `<run.config>`; continuations append revisions
under `<run.config.history>`; post recipes live under `<run.post_recipes>/<recipe-id>/`.
Storage classifies these as metadata, run-local materialized assets as inputs, and
canonical output subtrees by semantic component. Study creation uses the same fixed
member layout and stores aggregate analysis below `<run.analysis>`.

@section p61_code_sec 7. Code and Configuration Reproducibility

Every remote manifest records:

- the generated run, study, and case identities;
- the human label and tags;
- original paths and creation time;
- source and stored sizes;
- compression and chunk checksums;
- checkpoint steps and checkpoint format version;
- SHA-256 values for canonical copied YAML files;
- the shared release version, Git commit, and dirty-worktree build identity;
- external paths and restart dependencies; and
- declared restore/continue/reprocess capabilities.

The archive preserves generated configs and data, but it deliberately does not bundle
the source tree, compiler/MPI libraries, or binaries. Use `picurv version` to inspect
the active build and `picurv versions activate <release>` to select a recorded tagged
release before processing old data. Exact binary reproduction still requires the
original build/container environment; the release and commit identify source, not
external libraries.

The storage schema is versioned. Unsupported future or older schema versions are rejected explicitly rather than guessed.

Every run also writes `inputs/software.lock.json` at solve time: the release version,
Git commit, dirty-worktree status, and a SHA-256 of the simulator and postprocessor
executables the run is about to execute with, each with the PETSc it was built against,
alongside the generators and Python conductor; `environment` records the PETSc, MPI, and
compiler of the shell that staged the run, which need not be the same. The manifest's build identity says which source was checked out; the lock
says which bytes the run launches. For a run staged with pinned executables those bytes
are the copies in `<run.config.bin>`, which a rebuild of the installation does not touch;
for an unpinned Slurm job, the job-start identity check stops a rebuilt executable before
it runs.

A workspace can opt into stricter enforcement with a `reproducibility` block in
`.picurv-workspace.yml`:

```yaml
reproducibility:
  require_clean_release: true
  pin_executables: true
```

`require_clean_release` refuses to stage from a dirty tree or a commit past the active
release tag. `pin_executables: true` refuses to stage when the simulator or postprocessor
was built from another revision, and then pins them into every run staged in the
workspace. Both checks are opt-in and run before a run is created, not after; a workspace
running exploratory work leaves this block absent or empty.

The `--pin-executables` and `--no-pin-executables` switches on `run` and `sweep` override
the workspace setting for one staging.

@section p61_remote_sec 8. Remote Layout and Catalog

Each archive is an immutable object below the configured remote:

```text
<remote>/
  objects/<archive-id>/
    manifest.json          identity, provenance, and the chunks this archive is made of
    COMPLETE               written last, bound to the manifest digest
  blobs/<aa>/<sha256>      the payload itself, addressed by content
```

Payload is content-addressed and shared by every archive on the remote, which buys two
things. Identical content is stored once: a checkpoint that appears in two runs, or a
run archived twice under different labels, costs one copy. And an interrupted transfer
resumes — rerunning the same command re-packages the chunks but uploads only the ones
that are not already there, reporting each skip.

This is schema 2. Archives written under an earlier schema are not readable by this
version: `show`, `verify`, and `restore` refuse a manifest whose schema version does not
match rather than guess at a layout PICurv no longer writes, and `list` silently omits
such archives from its results rather than surface a per-archive error in a listing.

The globally unique archive ID is the durable machine identity. `--label` and `--tag KEY=VALUE` are the human control surface. `storage list --search` searches archive IDs, labels, run/study/case identities, and tags case-insensitively. For scripts and audits, use JSON output:

```bash
picurv storage list --format json
picurv storage status --run-dir runs/channel_20260824-143000 --format json
picurv storage show --archive-id 0123456789abcdef0123456789abcdef
```

@section p61_reference_sec 9. Command Reference

```text
picurv storage setup    configure and verify a non-secret rclone profile
picurv storage status   inspect local lifecycle/storage state; --check-remote confirms archives
picurv storage plan     preview chunks, compression, dependencies, and safety
picurv storage protect  upload and verify; retain all local files
picurv storage offload  upload and verify; prune verified heavy payload
picurv storage list     search completed remote archives
picurv storage show     print one complete remote manifest
picurv storage verify   checksum every chunk in one remote archive
picurv storage restore  restore a full archive or selected checkpoints
picurv storage prune    remove verified local asset objects nothing local still needs
```

Use `picurv storage --help` and `picurv storage <action> --help` for the complete option set.

@section p61_cap_comp_sec 9.1 Compression Policy Entries

@htmlinclude generated/capability_inventory_storage_compression.html

Every policy below is supported. Each was exercised against a Google Drive remote on a
3.5 GiB run of the turbulent-channel campaign, protected, sized, timed, restored to a new
directory, and compared file by file (`storage-campaign-grace-2026-09-30`). On that run (3.794 GB raw):

| Policy | Stored | Ratio | Protect wall / CPU | Peak memory | Restore |
|---|---|---|---|---|---|
| `none` | 3.795 GB | 1.000 | not timed | - | 59.5 s |
| `fast` | 2.671 GB | 0.704 | 12:57 / 114 s | 95 MB | 51.6 s |
| `balanced` | 2.652 GB | 0.699 | 13:33 / 137 s | 78 MB | 62.7 s |
| `maximum` | 2.462 GB | 0.649 | 30:24 / 1526 s | 3.8 GB | 2:42 |

The upload ran at about 3.4 MB/s and the download at 50-65 MB/s, so the upload dominated
`fast` and `balanced` and compression saved time as well as space; `maximum` was bound by
xz instead. These figures describe one data set and one network link.

@subsection p61_cap_comp_auto_sub auto

@anchor p61_cap_comp_auto

**Identity.** `picurv storage offload --compression auto`, or `compression: auto` in the storage profile. The default.

**What it does.** Chooses a concrete policy from the payload size: below 256 MiB it uses `none`, at or above 20 GiB it uses `maximum`, and everything between gets `balanced`.

**When to choose it.** Unless you have measured a reason not to. The thresholds encode the usual trade-off - small payloads are not worth the CPU, very large ones are worth the slowest compressor - and a fixed choice has to be re-justified as run sizes change.

**Parameters it owns.** None. The thresholds are constants (`AUTO_NO_COMPRESSION_BYTES`, `AUTO_MAXIMUM_COMPRESSION_BYTES`), not configuration.

**Interactions.** Resolves before the archive extension is chosen, so `auto` never appears in a filename. `picurv storage plan` reports the resolved policy without transferring anything.

**Diagnostics.** `picurv storage plan` prints the policy it resolved to and the payload size that decided it.

**Evidence.** Unit verified - `tests/test_storage.py` exercises the resolver and the archive path for this policy. Production exercised - on the cluster campaign `storage-campaign-grace-2026-09-30` it resolved a 3.5 GiB run to `balanced`.

**Limitations.** The thresholds are judgement, not measurement, and they take no account of the data's compressibility: an incompressible payload just above 256 MiB pays for `balanced` and gains nothing. The 20 GiB switch to `maximum` was not exercised; on the measured link `maximum` took 2.3 times as long as `balanced` and 3.8 GB of memory for an archive 7% smaller, so pin `--compression balanced` for large runs when time or login-node memory matters.

@subsection p61_cap_comp_none_sub none

@anchor p61_cap_comp_none

**Identity.** `--compression none` -> a `.tar` archive.

**What it does.** Archives without compressing. Bytes on disk equal bytes transferred.

**When to choose it.** For payloads that are already compressed, or when the archive is a staging step before something that compresses anyway. PICurv checkpoints are not in that class: they compressed by about 30% at `fast`.

**Parameters it owns.** None.

**Interactions.** Produces the largest artefact. It costs no CPU, but on a slow upload link it is not the fastest offload: transferring the extra bytes takes longer than compressing them.

**Diagnostics.** The `.tar` suffix in the catalog listing identifies it after the fact.

**Evidence.** Unit verified - `tests/test_storage.py` exercises the resolver and the archive path for this policy. Production exercised and benchmark characterized - `storage-campaign-grace-2026-09-30`.

**Limitations.** Storage cost is the full payload size, which for a long campaign is the dominant term.

@subsection p61_cap_comp_fast_sub fast

@anchor p61_cap_comp_fast

**Identity.** `--compression fast` -> a `.tar.gz` archive.

**What it does.** Compresses with `pigz` level 1 across the requested CPU workers when
available, otherwise gzip level 1 across independent archive chunks.

**When to choose it.** When offload time is on the critical path - clearing scratch before a deadline, or archiving between queued jobs. It gives most of `balanced`'s size reduction for noticeably less CPU.

**Parameters it owns.** None.

**Interactions.** Produces the same `.tar.gz` extension as `balanced`, so the suffix
does not distinguish them; the catalog records the policy, worker count, and compressor.

**Diagnostics.** Catalog metadata records the policy used, which is the only way to tell `fast` and `balanced` archives apart afterwards.

**Evidence.** Unit verified - `tests/test_storage.py` archives at this level. Production exercised and benchmark characterized - `storage-campaign-grace-2026-09-30`: 2.671 GB from 3.794 GB raw in 12:57, of which 114 s was CPU.

**Limitations.** Shares an extension with `balanced`, so an archive inspected outside PICurv cannot be identified by filename alone.

@subsection p61_cap_comp_balanced_sub balanced

@anchor p61_cap_comp_balanced

**Identity.** `--compression balanced` -> a `.tar.gz` archive. What `auto` selects in the middle size band.

**What it does.** Compresses with `pigz` level 6 across requested workers when
available, otherwise gzip level 6 across independent chunks.

**When to choose it.** The sensible fixed choice when you want to pin a policy rather than let `auto` decide - typically so that archive sizes stay comparable across a campaign as run sizes drift across the `auto` thresholds.

**Parameters it owns.** None.

**Interactions.** Same extension as `fast`; the catalog record distinguishes them.

**Diagnostics.** Reported by `picurv storage plan` and recorded in the catalog entry.

**Evidence.** Production exercised and benchmark characterized - `storage-campaign-grace-2026-09-30`: 2.652 GB from 3.794 GB raw in 13:33, of which 137 s was CPU. The storage tests package artifacts too small for `auto` to select it.

**Limitations.** On the measured data it stored 0.7% less than `fast` for 20% more CPU; whether gzip's default level is worth it for other data is not measured.

@subsection p61_cap_comp_maximum_sub maximum

@anchor p61_cap_comp_maximum

**Identity.** `--compression maximum` -> a `.tar.xz` archive. What `auto` selects at or above 20 GiB.

**What it does.** Compresses with `xz -T <workers> -9e`, which reaches the smallest
archives of the four at substantially higher CPU and memory cost.

**When to choose it.** For long-term archival of large campaigns that will rarely be restored - where storage is the recurring cost and decompression time is paid once, if ever.

**Parameters it owns.** None.

**Interactions.** Restore also parallelizes independent chunks. A single very large xz
chunk may still dominate latency, so chunk size and worker count should be planned
together.

**Diagnostics.** The `.tar.xz` suffix identifies it, and `picurv storage plan` reports it in advance.

**Evidence.** Unit verified — `tests/test_storage.py` creates and extracts a native xz
chunk while asserting the requested worker count. Production exercised and benchmark
characterized - `storage-campaign-grace-2026-09-30`: 2.462 GB from 3.794 GB raw in 30:24 at 85% CPU with a 3.8 GB peak,
restored in 2:42.

**Limitations.** xz memory use scales with its window and worker count: with 8 workers it
peaked at 3.8 GB. Request the compression on a compute node when cluster login-node policy
or memory is restrictive. Restore is also slower than for the gzip policies.

@section p61_cap_policy_sec 9.2 Offload Policy Entries

@htmlinclude generated/capability_inventory_storage_offload_policy.html

Every policy below is supported. Each was applied to its own 3.5 GiB run against a Google Drive remote, and the files left behind were compared with the documented components (`storage-campaign-grace-2026-09-30`): `metadata-only` left 720K, `restart-ready` 1.2G, and `analysis-ready` 674M. A restart from a checkpoint offloaded and restored by `restart-ready` ran normally.

@subsection p61_cap_policy_metadata_only_sub metadata-only

@anchor p61_cap_policy_metadata_only

**Identity.** `picurv storage offload --policy metadata-only`, or
`offload_policy: metadata-only` in a profile. The default.

**What it does.** Retains the local manifest, configuration, scheduler state, logs,
and storage marker after verified upload; other semantic payload is pruned.

**When to choose it.** Use it when the run is finished locally and the goal is maximum
scratch recovery while leaving enough identity to search, summarize logs, cancel, or
restore. Choose `restart-ready` for likely near-term continuation and `analysis-ready`
for local derived-data work.

**Parameters it owns.** `--keep-latest-checkpoint` optionally retains the newest
committed checkpoint in addition to the policy baseline.

**Interactions.** Post, restart, and continuation guards read the storage marker and
request the precise missing checkpoint or component instead of treating pruned data as
an incomplete run.

**Diagnostics.** `storage plan` reports retained and pruned byte estimates and names
the policy; `storage status` reports `COLD` after offload.

**Evidence.** Unit verified — `tests/test_storage.py` exercises the policy mapping,
pruning, state marker, and remote round trip. Production exercised - `storage-campaign-grace-2026-09-30`.

**Limitations.** Logs and metadata can still be large in pathological runs; the policy
does not truncate them.

@subsection p61_cap_policy_restart_ready_sub restart-ready

@anchor p61_cap_policy_restart_ready

**Identity.** `picurv storage offload --policy restart-ready`.

**What it does.** Retains metadata, logs, all run-local inputs, and the latest committed
checkpoint while pruning older checkpoints and derived/bulk output.

**When to choose it.** Use it for completed segments that are likely to continue soon.
It consumes more local space than `metadata-only` but avoids downloading the common
restart path. Use `analysis-ready` instead when plots and post outputs matter locally.

**Parameters it owns.** Latest-checkpoint retention is intrinsic and cannot be disabled
without selecting another policy.

**Interactions.** `--continue` and `--restart-from` can proceed if they request the
retained step. Other steps remain cold and trigger a selective restore instruction.

**Diagnostics.** The plan names the exact retained checkpoint; the storage marker lists
`inputs` and `checkpoint:<step>` in `retained_components`.

**Evidence.** Unit verified — `tests/test_storage.py` exercises the policy mapping and
latest-checkpoint retention behavior. Production exercised - `storage-campaign-grace-2026-09-30`.

**Limitations.** It retains only one checkpoint; branching from older states requires
a selective remote restore.

@subsection p61_cap_policy_analysis_ready_sub analysis-ready

@anchor p61_cap_policy_analysis_ready

**Identity.** `picurv storage offload --policy analysis-ready`.

**What it does.** Retains metadata, logs, `<run.analysis>`, and `<run.visualization>`
while pruning raw output, inputs, and checkpoints unless the latest checkpoint option
is added.

**When to choose it.** Use it after solver work is done but figures, statistics,
spectra, or comparisons remain active. Choose `metadata-only` when even derived output
can be cold, or `restart-ready` when continuation is more likely than analysis.

**Parameters it owns.** `--keep-latest-checkpoint` optionally adds restart readiness.

**Interactions.** Existing derived results remain readable; rerunning post may still
require restoring source checkpoints or raw output.

A lineage `.pvd` can reference visualization files in other runs. Retaining the
child's visualization alone does not retain those ancestor files: keep each
referenced run's visualization accessible and preserve their relative locations.
Existing PVDs carry physical times even after checkpoints are pruned; generating a
new index without those recorded times requires restoring checkpoint metadata.

**Diagnostics.** `storage plan` separates retained analysis/visualization bytes from
pruned bytes, and the marker records both retained components.

**Evidence.** Unit verified — `tests/test_storage.py` exercises all named policy
mappings and semantic component classification. Production exercised - `storage-campaign-grace-2026-09-30`.

**Limitations.** It cannot infer whether a particular future analysis needs raw fields;
restore those inputs explicitly when required.

@section p61_cap_retain_sec 9.3 Retention Component Entries

@htmlinclude generated/capability_inventory_storage_retention_component.html

Every component below is supported. On a Google Drive remote (`storage-campaign-grace-2026-09-30`), `--policy metadata-only --retain visualization --drop logs` kept every visualization file, pruned every log the preset would otherwise keep, and pruned the rest as the preset does; a whole restore returned every file bit for bit. The other components were exercised through the presets. `raw-output` held no data in those runs; it is supported on the owner's decision of 2026-10-01, because it is classified and selected by the same code as the components that were exercised.

A named `--policy` is a preset, not a ceiling. `--retain` and `--drop` adjust one
component at a time on top of whichever preset is in force, so a campaign whose
retention needs do not match any single preset does not have to pick the closest one
and accept the rest. Both flags are repeatable and accept comma-separated names. The
preset still decides every component neither flag mentions.

Four components are never selectable, because no correct offload prunes them:
`metadata` (a cold artifact that cannot say what it is cannot be restored), `assets`
(reclaimed only by the reference-aware `storage prune --assets --unused-locally`),
`workspace-config` and `workspace-inputs` (a workspace protect is a backup, not a
handover of the user's own files), and anything storage could not classify.

```bash
# Keep the figures this preset keeps, and the checkpoints it would not.
picurv storage offload --run-dir runs/my_run --policy analysis-ready --retain checkpoints

# Free the largest thing first and leave the rest of the preset alone.
picurv storage offload --run-dir runs/my_run --policy restart-ready --drop inputs
```

`storage plan` prints the resolved component set, plus which components each flag
moved, so the effect is visible before anything is uploaded or pruned.

@subsection p61_cap_retain_checkpoints_sub checkpoints

@anchor p61_cap_retain_checkpoints

**Identity.** `picurv storage offload --retain checkpoints` / `--drop checkpoints`.

**What it does.** Selects every committed checkpoint bundle at once, whatever its step.
Retaining it keeps the entire saved trajectory local after upload.

**When to choose it.** Retain it when the run's states are still being branched from at
several points — a restart study, or a campaign whose branch step is not yet decided.
Drop it when the trajectory is safely uploaded and scratch pressure is the binding
constraint. For the common case of keeping exactly one restart point, use
`--keep-latest-checkpoint` instead; it is narrower and cheaper.

**Parameters it owns.** None of its own. It is mutually exclusive with
`--drop-all-checkpoints`, which asks for the opposite, and it supersedes
`--keep-latest-checkpoint` by keeping every step rather than one.

**Interactions.** With it retained, `--restart-from` can branch from any step without a
selective restore. A committed bundle is identified by the `-checkpoint_step` its own
`checkpoint.meta` records, so a bundle copied under a new directory name is still
classified by the step it actually holds.

**Diagnostics.** `storage plan` reports `Kept checkpoint: every committed step (N)`
instead of naming one step, and lists `checkpoints` under both `Kept components` and
`Retained by flag`. After offload the storage marker records each surviving
`checkpoint:<step>` in `retained_components`.

**Evidence.** Unit verified — `tests/test_storage.py` asserts that every step is
retained under it, that `--keep-latest-checkpoint` retains only the newest, and that
the conflict with `--drop-all-checkpoints` is refused. Production exercised - `storage-campaign-grace-2026-09-30`: every checkpoint pruned by `metadata-only` and `analysis-ready`, the latest kept by `restart-ready`, each restored bit for bit.

**Limitations.** It is the most expensive selection available; on a long run the
checkpoint set is usually the bulk of local size, so retaining it recovers almost no
scratch.

@subsection p61_cap_retain_logs_sub logs

@anchor p61_cap_retain_logs

**Identity.** `picurv storage offload --retain logs` / `--drop logs`.

**What it does.** Selects `<run.logs>`: solver and post-processor console output,
convergence histories, and scheduler stdout/stderr.

**When to choose it.** Every named preset already retains it, so `--retain logs` matters
only when another flag or a future preset would not. Drop it when a run's logs are
themselves the large artifact — a long run at high verbosity — and the uploaded copy is
enough.

**Parameters it owns.** None.

**Interactions.** `picurv summarize` reads this directory. Dropping it makes
`summarize --plot` unavailable locally until the component is restored, and the command
says so rather than reporting an empty history.

**Diagnostics.** `storage plan` lists `logs` in `Kept components`, and names it under
`Dropped by flag` when it was removed from a preset that would have kept it.

**Evidence.** Unit verified — `tests/test_storage.py` asserts the component is
selectable in both directions against a preset that retains it by default. Production exercised - `storage-campaign-grace-2026-09-30`: `--drop logs` pruned all 7 logs from a `metadata-only` offload.

**Limitations.** Dropping logs removes the cheapest evidence a run leaves behind; the
space recovered is rarely worth it outside pathological verbosity settings.

@subsection p61_cap_retain_analysis_sub analysis

@anchor p61_cap_retain_analysis

**Identity.** `picurv storage offload --retain analysis` / `--drop analysis`.

**What it does.** Selects `<run.analysis>` — metrics, field statistics, spectra, and
plots.

**When to choose it.** Retain it on top of `metadata-only` or `restart-ready` when the
solver work is finished but figures and derived numbers are still being read. Drop it
from `analysis-ready` when the derived data has already been collected into a paper or
a study-level table and only the raw states still matter.

**Parameters it owns.** None.

**Interactions.** Re-deriving a dropped analysis requires the sources it was computed
from, so dropping `analysis` while also dropping `checkpoints` and `raw-output` means a
restore is the only way back to those numbers.

**Diagnostics.** `storage plan` separates retained from pruned bytes, and lists
`analysis` under `Retained by flag` or `Dropped by flag` according to which flag moved
it. `storage status` reports `PARTIAL` for a run whose analysis was pruned.

**Evidence.** Unit verified — `tests/test_storage.py` asserts the component is added to
a preset that omits it and removed from one that includes it. Production exercised - `storage-campaign-grace-2026-09-30`: kept by `analysis-ready`, pruned by `metadata-only` and `restart-ready`, restored bit for bit.

**Limitations.** It is a single switch over the whole analysis tree; individual metrics,
spectra, or plot sets are not separately selectable.

@subsection p61_cap_retain_visualization_sub visualization

@anchor p61_cap_retain_visualization

**Identity.** `picurv storage offload --retain visualization` / `--drop visualization`.

**What it does.** Selects `<run.visualization>`: the VTK output the post-processor
writes for viewing.

**When to choose it.** Retain it while a run is being inspected interactively in
ParaView or VisIt. Drop it as soon as that is finished — visualization output is
usually the second-largest component after checkpoints, and it is fully re-derivable
from the states it was written from.

**Parameters it owns.** None.

**Interactions.** Re-deriving it means re-running `picurv run --post-process`, which
needs the source checkpoints locally. Dropping visualization and checkpoints together
makes that a restore rather than a recompute.

**Diagnostics.** `storage plan` lists `visualization` in the resolved `Kept components`
line, and the per-component chunk table reports its packaged size, so its share of the
archive is visible before the upload starts.

**Evidence.** Unit verified — `tests/test_storage.py` asserts the component is
selectable in both directions. Production exercised - `storage-campaign-grace-2026-09-30`: `--retain visualization` kept all 5 files of a `metadata-only` offload.

**Limitations.** One switch covers every post recipe's output; a single recipe's
directory cannot be selected on its own.

@subsection p61_cap_retain_inputs_sub inputs

@anchor p61_cap_retain_inputs

**Identity.** `picurv storage offload --retain inputs` / `--drop inputs`.

**What it does.** Selects the run's own `<run.inputs>` — the staged grid, initial
condition, inlet profiles, and materialized restart bundle. It does **not** select the
workspace's `inputs/`, which no policy may prune.

**When to choose it.** Retain it when the run will be continued and its staged grid is
expensive to rebuild. Drop it when the assets are still published in the workspace
asset store, where the run's `assets.lock.yml` can find them again by identity.

**Parameters it owns.** None.

**Interactions.** Run inputs are normally reflinks or hardlinks into `assets/`, so
dropping them recovers space only once the shared object is also gone. The
`assets.lock.yml` that names those objects is `metadata` and is never pruned, so a cold
run can still state what it consumed.

**Diagnostics.** `storage plan` lists `inputs` in `Kept components`; `storage status`
reports the run `COLD` or `PARTIAL` once it was pruned, and `--restart-from` or
`--continue` names the exact missing component instead of reporting a broken run.

**Evidence.** Unit verified — `tests/test_storage.py` asserts the component is
selectable in both directions, and that the always-retained workspace components are
unaffected by it. Production exercised - `storage-campaign-grace-2026-09-30`: pruned by `metadata-only` and `analysis-ready` except the two metadata files, kept by `restart-ready`.

**Limitations.** Dropping it does not free the underlying asset object, which
`storage prune --assets --unused-locally` owns and removes only when no active local
run still references it.

@subsection p61_cap_retain_raw_output_sub raw-output

@anchor p61_cap_retain_raw_output

**Identity.** `picurv storage offload --retain raw-output` / `--drop raw-output`.

**What it does.** Selects anything under `<run.output>` that is neither a committed
checkpoint, nor analysis, nor visualization.

**When to choose it.** Retain it when a run writes bulk solver output that a local
workflow still consumes directly. Drop it in the ordinary case: no preset retains it,
because it is the component most likely to be both large and re-derivable.

**Parameters it owns.** None.

**Interactions.** An incomplete checkpoint — a bundle still being written — is refused
before packaging rather than classified here, so this never becomes a way to archive a
run mid-write.

**Diagnostics.** `storage plan` shows a `raw-output` chunk with its file count and
uncompressed size, which is how an unexpected writer under `<run.output>` is noticed:
the chunk is larger than the run should produce.

**Evidence.** Unit verified — `tests/test_storage.py` asserts the component is
selectable in both directions, and that a bundle whose step cannot be identified
becomes `unclassified` rather than falling into this component. The cluster campaign
archived and restored it, but it held no files there, so no data has passed through it
on a real remote.

**Limitations.** It is defined by what it is not, so an unexpected writer under
`<run.output>` lands here and becomes prunable. Output that must survive belongs under
the analysis or visualization tree, which the run layout defines for that purpose.

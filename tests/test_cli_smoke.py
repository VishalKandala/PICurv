"""!
@file test_cli_smoke.py
@brief Pytest smoke and contract coverage for the `picurv` CLI.
"""

import functools
import importlib.machinery
import importlib.util
import hashlib
import json
import math
import os
import shutil
import subprocess
import re
import struct
import sys
import time
from types import SimpleNamespace
from pathlib import Path
from xml.etree import ElementTree

import pytest
import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
PICURV = REPO_ROOT / "picurv_cli" / "picurv"
PICURV_CORE = REPO_ROOT / "picurv_cli" / "core.py"
PROFILE_GEN = REPO_ROOT / "generators" / "profile.gen"
IC_GEN = REPO_ROOT / "generators" / "ic.gen"
PLOT_GEN = REPO_ROOT / "generators" / "plot.gen"
FIXTURES = REPO_ROOT / "tests" / "fixtures"
REPORTING_CONTRACT = json.loads(
    (REPO_ROOT / "tests" / "tooling" / "user_facing_reporting_contract.json").read_text(encoding="utf-8")
)


def run_picurv(args, cwd=REPO_ROOT, env=None):
    """!
    @brief Run the `picurv` CLI and capture the completed-process result.
    @param[in] args Command-line style argument list supplied to the function.
    @param[in] cwd Working directory override supplied to the function.
    @param[in] env Environment override mapping supplied to the function.
    @return Value returned by `run_picurv()`.
    """
    cmd = [sys.executable, str(PICURV)] + list(args)
    merged_env = os.environ.copy()
    if env:
        merged_env.update(env)
    return subprocess.run(cmd, cwd=str(cwd), text=True, capture_output=True, timeout=60, check=False, env=merged_env)


def make_workspace(root: Path, name: str = "workspace") -> Path:
    """!
    @brief Create an initialized PICurv workspace for commands that require one.
    @param[in] root Parent directory the workspace is created beneath.
    @param[in] name Workspace directory name.
    @return Initialized workspace root.
    """
    picurv = load_picurv_module()
    workspace = root / name
    workspace.mkdir()
    picurv.initialize_workspace_root(str(workspace), "test")
    return workspace


def published_asset_payload(workspace: Path, kind: str) -> Path:
    """!
    @brief Resolve the payload root of the one published asset object of a kind.
    @param[in] workspace Initialized workspace root.
    @param[in] kind Asset kind key, such as `grid` or `initial-condition`.
    @return Payload directory inside the published content-addressed object.
    """
    picurv = load_picurv_module()
    kind_root = workspace / "assets" / "objects" / picurv.ASSET_KIND_DIRECTORIES[kind]
    objects = sorted(path for path in kind_root.iterdir() if path.is_dir())
    assert len(objects) == 1, f"expected exactly one published {kind} object, found {objects}"
    return objects[0] / "payload"


def read_profile_info(payload_root: Path) -> dict:
    """!
    @brief Parse the generated `profile.info` summary into per-profile mappings.
    @param[in] payload_root Published inlet-profile payload root.
    @return Mapping of profile section name to its key/value pairs.
    """
    text = (payload_root / "inputs" / "inlet_profiles" / "profile.info").read_text(encoding="utf-8")
    profiles, current = {}, None
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if line.startswith("[") and line.endswith("]"):
            current = profiles.setdefault(line[1:-1], {})
        elif current is not None and "=" in line:
            key, _, value = line.partition("=")
            current[key.strip()] = value.strip()
    return profiles


def write_eulerian_checkpoint(
    directory: Path,
    step: int,
    content: str = "euler_data",
    include_particles: bool = False,
    fields=("Ucat", "Ucont", "Ucont_rm1", "P", "CellType"),
) -> Path:
    """!
    @brief Write the complete Eulerian checkpoint set consumed by `ReadSimulationFields()`.
    @param[in] directory Checkpoint output or restart root.
    @param[in] step Checkpoint step to write.
    @param[in] content Test payload stored in each field file.
    @param[in] include_particles Whether to include a particle payload.
    @param[in] fields Eulerian fields to place in the manifest.
    @return Path to the committed test bundle.
    """
    bundle = directory / "checkpoints" / f"step_{step:012d}"
    eulerian = bundle / "eulerian" / "block_0000"
    eulerian.mkdir(parents=True, exist_ok=True)
    payloads = []
    for field in fields:
        payload = eulerian / f"{field}.dat"
        payload.write_text(content, encoding="utf-8")
        payloads.append((f"eulerian/block_0000/{field}.dat", "eulerian", field, 0))
    if include_particles:
        particles = bundle / "particles"
        particles.mkdir()
        payload = particles / "position.dat"
        payload.write_text(content, encoding="utf-8")
        payloads.append(("particles/position.dat", "particle", "position", -1))

    lines = [
        "-checkpoint_format picurv-checkpoint",
        "-checkpoint_version 1",
        f"-checkpoint_petsc_index_bytes {petsc_index_bytes()}",
        f"-checkpoint_step {step}",
        f"-checkpoint_time {step * 0.1:.17g}",
        "-checkpoint_dt 0.1",
        "-checkpoint_reason test",
        "-checkpoint_geometry_sha256 " + "0" * 64,
        "-checkpoint_block_count 1",
        f"-checkpoint_particles {'true' if include_particles else 'false'}",
        f"-checkpoint_particle_count {1 if include_particles else 0}",
        "-checkpoint_les false",
        f"-checkpoint_payload_count {len(payloads)}",
        "-checkpoint_block_0_im 4",
        "-checkpoint_block_0_jm 4",
        "-checkpoint_block_0_km 4",
        "-checkpoint_periodic 0,0,0",
    ]
    for index, (relative, kind, field, block) in enumerate(payloads):
        payload = bundle / relative
        lines.extend([
            f"-checkpoint_payload_{index}_path {relative}",
            f"-checkpoint_payload_{index}_kind {kind}",
            f"-checkpoint_payload_{index}_field {field}",
            f"-checkpoint_payload_{index}_block {block}",
            f"-checkpoint_payload_{index}_layout test",
            f"-checkpoint_payload_{index}_components 1",
            f"-checkpoint_payload_{index}_logical_type PetscScalar",
            f"-checkpoint_payload_{index}_global_size 1",
            f"-checkpoint_payload_{index}_encoding test",
            f"-checkpoint_payload_{index}_bytes {payload.stat().st_size}",
        ])
    metadata = bundle / "checkpoint.meta"
    metadata.write_text("\n".join(lines) + "\n", encoding="utf-8")
    (bundle / "COMMITTED").write_text(
        hashlib.sha256(metadata.read_bytes()).hexdigest() + "\n", encoding="ascii"
    )
    return bundle


@pytest.mark.parametrize("command", sorted(REPORTING_CONTRACT["cli_commands"]))
def test_every_declared_user_facing_command_has_contextual_help(command):
    """!
    @brief Every reporting-contract command exposes its contextual help surface.
    @param[in] command CLI subcommand selected from the reporting contract.
    """
    result = run_picurv([command, "--help"])

    assert result.returncode == 0, result.stderr
    assert REPORTING_CONTRACT["cli_commands"][command]["context"] in result.stdout


def create_fake_matplotlib(tmp_path: Path) -> Path:
    """!
    @brief Create a minimal fake matplotlib.pyplot package for plotting CLI tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Directory to prepend to PYTHONPATH.
    """
    package_root = tmp_path / "fake-python"
    package_dir = package_root / "matplotlib"
    package_dir.mkdir(parents=True)
    (package_dir / "__init__.py").write_text("", encoding="utf-8")
    (package_dir / "pyplot.py").write_text(
        "\n".join(
            [
                "from pathlib import Path",
                "def get_backend(): return 'Agg'",
                "def figure(*args, **kwargs): pass",
                "def plot(*args, **kwargs): pass",
                "def xlabel(*args, **kwargs): pass",
                "def ylabel(*args, **kwargs): pass",
                "def title(*args, **kwargs): pass",
                "def yscale(*args, **kwargs): pass",
                "def grid(*args, **kwargs): pass",
                "def legend(*args, **kwargs): pass",
                "def tight_layout(*args, **kwargs): pass",
                "def show(*args, **kwargs): pass",
                "def close(*args, **kwargs): pass",
                "def savefig(path, *args, **kwargs): Path(path).write_bytes(b'fake-png')",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return package_root


def create_broken_matplotlib(tmp_path: Path) -> Path:
    """!
    @brief Create a matplotlib package that deterministically fails to import.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Directory to prepend to PYTHONPATH.
    """
    package_root = tmp_path / "broken-python"
    package_dir = package_root / "matplotlib"
    package_dir.mkdir(parents=True)
    (package_dir / "__init__.py").write_text("raise ImportError('matplotlib intentionally unavailable')\n", encoding="utf-8")
    return package_root


def create_matplotlib_with_missing_dependency(tmp_path: Path, dependency: str) -> Path:
    """!
    @brief Create a matplotlib package that reports one missing transitive dependency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] dependency Missing module name to report.
    @return Directory to prepend to PYTHONPATH.
    """
    package_root = tmp_path / "missing-dependency-python"
    package_dir = package_root / "matplotlib"
    package_dir.mkdir(parents=True)
    (package_dir / "__init__.py").write_text(
        f"raise ModuleNotFoundError(\"No module named '{dependency}'\", name='{dependency}')\n",
        encoding="utf-8",
    )
    return package_root


def load_picurv_module():
    """!
    @brief Load the conductor core as an importable module for white-box CLI tests.
    @return Value returned by `load_picurv_module()`.
    """
    loader = importlib.machinery.SourceFileLoader("picurv_module", str(PICURV_CORE))
    spec = importlib.util.spec_from_loader("picurv_module", loader)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def write_canonical_picgrid(path: Path, dims=(3, 3, 3)) -> Path:
    """!
    @brief Write a minimal canonical PICGRID payload for file-grid tests.
    @param[in] path Filesystem path argument passed to `write_canonical_picgrid()`.
    @param[in] dims Argument passed to `write_canonical_picgrid()`.
    @return Value returned by `write_canonical_picgrid()`.
    """
    im, jm, km = dims
    lines = ["PICGRID", "1", f"{im} {jm} {km}"]
    for k in range(km):
        for j in range(jm):
            for i in range(im):
                lines.append(f"{float(i):.8e} {float(j):.8e} {float(k):.8e}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_stretched_picgrid(path: Path, dims=(5, 5, 3)) -> Path:
    """!
    @brief Write a canonical PICGRID with stretched transverse coordinates.
    @param[in] path Filesystem path argument passed to `write_stretched_picgrid()`.
    @param[in] dims Grid node dimensions.
    @return Output path.
    """
    im, jm, km = dims
    lines = ["PICGRID", "1", f"{im} {jm} {km}"]
    for k in range(km):
        for j in range(jm):
            y = (float(j) / float(jm - 1)) ** 1.7 if jm > 1 else 0.0
            for i in range(im):
                x = (float(i) / float(im - 1)) ** 2.0 if im > 1 else 0.0
                lines.append(f"{x:.16e} {y:.16e} {float(k):.16e}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_petsc_vec_binary(path: Path, values) -> Path:
    """!
    @brief Write a minimal PETSc binary VecView real64 payload for tests.
    @param[in] path Output binary path.
    @param[in] values Scalar values to store.
    @return Output path.
    """
    values = [float(value) for value in values]
    with path.open("wb") as fout:
        fout.write(struct.pack(">ii" if petsc_index_bytes() == 4 else ">qq", 1211214, len(values)))
        fout.write(struct.pack(">" + "d" * len(values), *values))
    return path


def petsc_index_bytes() -> int:
    """!
    @brief PetscInt width of the solver under test, which staged and fixture files must use.
    @return 4 or 8.
    """
    return load_picurv_module().runtime_petsc_index_bytes()


def petsc_index_args() -> list:
    """!
    @brief Generator arguments naming the build's PetscInt width, as the conductor passes them.
    @return Argument list.
    """
    return load_picurv_module().petsc_index_arguments(petsc_index_bytes())


def write_sized_ic_generator(path: Path) -> Path:
    """!
    @brief Write a custom ic_gen script that sizes a zero Ucat from the staged grid.
    @param[in] path Script output path.
    @return Script output path.
    """
    path.write_text(
        "import argparse, struct\n"
        "p=argparse.ArgumentParser()\n"
        "p.add_argument('-c', required=True)\n"
        "p.add_argument('--field', required=True)\n"
        "p.add_argument('--output', required=True)\n"
        "p.add_argument('--grid', required=True)\n"
        "p.add_argument('--length-ref', type=float, default=1.0)\n"
        "p.add_argument('--velocity-ref', type=float, default=1.0)\n"
        "p.add_argument('--petsc-index-bytes', type=int, default=4)\n"
        "a=p.parse_args()\n"
        "lines=[l for l in open(a.grid) if l.strip() and not l.startswith('#')]\n"
        "n=[int(t)+1 for t in lines[2].split()]\n"
        "size=n[0]*n[1]*n[2]*3\n"
        "head='>ii' if a.petsc_index_bytes==4 else '>qq'\n"
        "open(a.output,'wb').write(struct.pack(head,1211214,size)+struct.pack('>%dd'%size,*([0.0]*size)))\n",
        encoding="utf-8",
    )
    return path


def write_fake_ic_generator(path: Path, require_grid_run: bool = False) -> Path:
    """!
    @brief Write a tiny ic.gen-compatible script that copies its config payload.
    @param[in] path Script output path.
    @param[in] require_grid_run Require a staged run grid before generation.
    @return Script output path.
    """
    grid_assertion = "assert a.grid and pathlib.Path(a.grid).is_file()\n" if require_grid_run else ""
    path.write_text(
        "import argparse, pathlib, shutil\n"
        "p=argparse.ArgumentParser()\n"
        "p.add_argument('-c', required=True)\n"
        "p.add_argument('--field', required=True)\n"
        "p.add_argument('--output', required=True)\n"
        "p.add_argument('--grid')\n"
        "p.add_argument('--length-ref', type=float, default=1.0)\n"
        "p.add_argument('--velocity-ref', type=float, default=1.0)\n"
        "p.add_argument('--petsc-index-bytes', type=int, default=4)\n"
        "a=p.parse_args()\n"
        + grid_assertion +
        "shutil.copy2(a.c, a.output)\n",
        encoding="utf-8",
    )
    return path


def write_profile_generator_wrapper(path: Path, marker: Path) -> Path:
    """!
    @brief Write a profile.gen-compatible wrapper that records use and delegates.
    @param[in] path Wrapper script output path.
    @param[in] marker Marker file written when the wrapper runs.
    @return Wrapper script path.
    """
    path.write_text(
        "import pathlib, subprocess, sys\n"
        f"pathlib.Path({str(marker)!r}).write_text('used\\n', encoding='utf-8')\n"
        f"raise SystemExit(subprocess.run([sys.executable, {str(PROFILE_GEN)!r}, *sys.argv[1:]]).returncode)\n",
        encoding="utf-8",
    )
    return path


def test_structured_initial_condition_modes_resolve_to_c_contract(tmp_path):
    """!
    @brief Verify structured generated/file ICs map to the compact C-side modes.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    expression = picurv.resolve_initial_condition_config(
        {"source": {"components": "curvilinear", "expression": {"u_zeta": 2.0}}},
        [],
        scales={"length_ref": 1.0, "velocity_ref": 2.0},
    )
    assert expression["kind"] == "source"
    assert expression["source"]["frame"] == "curvilinear"

    source = write_petsc_vec_binary(tmp_path / "velocity.dat", [1.0, 2.0, 3.0])
    file_ic = picurv.resolve_initial_condition_config(
        {"source": {"type": "file", "field": "Ucat", "path": str(source)}},
        [],
        scales={"length_ref": 1.0, "velocity_ref": 1.0},
    )
    assert file_ic["field_name"] == "ufield"
    assert file_ic["field_code"] == 0


def test_file_initial_condition_rejects_multiblock_contract(tmp_path):
    """!
    @brief Verify the first file IC implementation rejects ambiguous multiblock input.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    source = write_petsc_vec_binary(tmp_path / "velocity.dat", [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="single-block"):
        picurv.resolve_initial_condition_config(
            {"source": {"type": "file", "field": "Ucat", "path": str(source)}},
            [[], []],
            scales={"length_ref": 1.0, "velocity_ref": 1.0},
        )


def test_ic_gen_runs_a_custom_script_and_its_expression_config_is_retired(tmp_path):
    """!
    @brief Verify ic_gen takes a script, and without one names the source that replaced its config.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    config_file = write_petsc_vec_binary(tmp_path / "config.dat", [1.0, 2.0, 3.0])
    with pytest.raises(ValueError, match="components: contravariant"):
        picurv.resolve_initial_condition_config(
            {"source": {"generator": "ic_gen", "params": {"field": "Ucat", "config_file": str(config_file)}}},
            [[]],
            scales={"length_ref": 1.0, "velocity_ref": 1.0},
        )
    custom = picurv.resolve_initial_condition_config(
        {"source": {"generator": "ic_gen", "params": {
                "field": "Ucat",
                "config_file": str(config_file),
                "script": "tools/custom_ic.py",
            }}},
        [[]],
        scales={"length_ref": 1.0, "velocity_ref": 1.0},
    )
    assert custom["script"] == "tools/custom_ic.py"


def test_absolutize_case_external_paths_preserves_generator_and_profile_sources(tmp_path):
    """!
    @brief Verify sweep materialization preserves IC and prescribed-profile external paths.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    case_path = tmp_path / "source" / "case.yml"
    case_path.parent.mkdir()
    case_cfg = {
        "properties": {
            "initial_conditions": {"source": {"generator": "ic_gen", "params": {"script": "tools/ic.py", "config_file": "config/ic.yml"}}}
        },
        "boundary_conditions": [
            {
                "handler": "prescribed_velocity",
                "source": {
                        "type": "field_slice",
                        "script": "tools/profile.py",
                        "field_file": "old/ufield.dat",
                        "grid_file": "old/grid.run",
                        "source_case": "old/case.yml",
                    },
            },
        ],
    }

    picurv.absolutize_case_external_paths(case_cfg, str(case_path))

    source_dir = case_path.parent
    ic = case_cfg["properties"]["initial_conditions"]["source"]["params"]
    field_slice = case_cfg["boundary_conditions"][0]["source"]
    assert ic["script"] == str(source_dir / "tools" / "ic.py")
    assert ic["config_file"] == str(source_dir / "config" / "ic.yml")
    assert field_slice["script"] == str(source_dir / "tools" / "profile.py")
    assert field_slice["field_file"] == str(source_dir / "old" / "ufield.dat")
    assert field_slice["grid_file"] == str(source_dir / "old" / "grid.run")
    assert field_slice["source_case"] == str(source_dir / "old" / "case.yml")


def test_stage_initial_condition_file_uses_readfielddata_layout(tmp_path):
    """!
    @brief Verify file IC staging uses the filename expected by ReadFieldData.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    source = write_petsc_vec_binary(tmp_path / "velocity.dat", [1.0, 2.0, 3.0])
    case_path = tmp_path / "case.yml"
    case_path.write_text("{}\n", encoding="utf-8")
    resolved = {
        "kind": "file",
        "source_file": str(source),
        "field_name": "ufield",
        "field_code": 0,
        "scales": {"length_ref": 1.0, "velocity_ref": 1.0},
    }
    summary = picurv.stage_initial_condition_file(str(tmp_path / "run"), str(case_path), resolved)
    assert Path(summary["staged"]).name == "ufield00000_0.dat"
    assert Path(summary["staged"]).read_bytes() == source.read_bytes()


def test_generate_solver_control_file_stages_ic_gen_after_grid(tmp_path):
    """!
    @brief Verify solve control generation stages ic_gen output after grid.run.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    source = write_petsc_vec_binary(tmp_path / "generator_input.dat", [1.0, 2.0, 3.0])
    write_fake_ic_generator(tmp_path / "ic.gen", require_grid_run=True)
    grid_file = write_canonical_picgrid(tmp_path / "grid.picgrid")
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {
            "field": "Ucat",
            "script": "ic.gen",
            "config_file": str(source),
        }}}
    case_cfg["grid"] = {"mode": "file", "source_file": str(grid_file)}
    case_path = tmp_path / "case.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo", monitor_cfg, source_files)

    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-ic_field 0" in content
    assert "-ic_dir " in content
    assert "-solution_convergence_enabled true" in content
    assert "-solution_convergence_mode \"STEADY_DETERMINISTIC\"" in content
    assert "-observations_config_file" not in content
    assert not (run_dir / "config" / "observations.run").exists()
    assert (run_dir / "inputs" / "initial_condition" / "ufield00000_0.dat").is_file()


def test_generate_solver_control_file_stages_ic_gen_with_programmatic_grid(tmp_path):
    """!
    @brief Verify ic_gen is staged after a grid.run is materialized for programmatic_c mode.
    @details The fake generator requires a real `--grid` file
             (write_fake_ic_generator(require_grid_run=True)) and asserts it exists before
             running, so this only passes if generate_solver_control_file's own bridge
             (generate_picgrid_from_programmatic_settings) actually landed on disk first.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    source = write_petsc_vec_binary(tmp_path / "generator_input.dat", [1.0, 2.0, 3.0])
    write_fake_ic_generator(tmp_path / "ic.gen", require_grid_run=True)
    case_cfg["grid"] = {
        "mode": "programmatic_c",
        "programmatic_settings": {
            "im": 2, "jm": 2, "km": 2,
            "xMins": 0.0, "xMaxs": 1.0,
            "yMins": 0.0, "yMaxs": 1.0,
            "zMins": 0.0, "zMaxs": 1.0,
            "rxs": 1.0, "rys": 1.0, "rzs": 1.0,
            "cgrids": 0,
        },
    }
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {
            "field": "Ucat",
            "script": "ic.gen",
            "config_file": str(source),
        }}}
    case_path = tmp_path / "case.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo", monitor_cfg, source_files)

    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    bridge_grid = run_dir / "inputs" / "grid" / "grid.run"
    assert bridge_grid.is_file()
    assert bridge_grid.read_text(encoding="utf-8").splitlines()[:2] == ["PICGRID", "1"]
    staged_ic = run_dir / "inputs" / "initial_condition" / "ufield00000_0.dat"
    assert staged_ic.is_file()

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-ic_field" in content
    # The solver still builds its own grid; the bridge is a side artifact for ic.gen only.
    assert "-grid_file" not in content
    assert "-grid" in content


@pytest.mark.parametrize(
    ("eulerian_source", "start_step"),
    [("load", 0), ("solve", 3)],
)
def test_generate_solver_control_file_ignores_superseded_file_ic(
    tmp_path, capsys, eulerian_source, start_step
):
    """!
    @brief Verify load and restart authority suppress file IC staging.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest output-capture fixture.
    @param[in] eulerian_source Eulerian source selected for the test.
    @param[in] start_step Start step selected for the test.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    source = write_petsc_vec_binary(tmp_path / "velocity.dat", [1.0, 2.0, 3.0])
    case_cfg["properties"]["initial_conditions"] = {"source": {"type": "file", "field": "Ucat", "path": str(source)}}
    case_cfg["run_control"]["start_step"] = start_step
    solver_cfg["operation_mode"]["eulerian_field_source"] = eulerian_source
    case_path = tmp_path / "case.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo", monitor_cfg, source_files)

    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    captured = capsys.readouterr()
    assert "-ic_dir " not in content
    assert not (run_dir / "inputs" / "initial_condition" / "ufield00000_0.dat").exists()
    assert "Initial condition not applied" in captured.out


def test_precompute_materializes_ic_gen_initial_condition(tmp_path, monkeypatch):
    """!
    @brief Verify precompute runs ic_gen and stages its PETSc Vec output.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] monkeypatch Pytest monkeypatch fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    workspace = make_workspace(tmp_path)
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    write_petsc_vec_binary(
        workspace / "config" / "initial_conditions" / "generator_input.dat", [1.0, 2.0, 3.0]
    )
    write_fake_ic_generator(workspace / "config" / "initial_conditions" / "ic.gen")
    write_canonical_picgrid(workspace / "inputs" / "grids" / "grid.picgrid")
    case_cfg["grid"] = {"mode": "file", "source_file": "inputs/grids/grid.picgrid"}
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {
            "field": "Ucont",
            "config_file": "config/initial_conditions/generator_input.dat",
            "script": "config/initial_conditions/ic.gen",
        }}}
    case_path = workspace / "config" / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    picurv.precompute_workflow(SimpleNamespace(case=str(case_path), only="all"))

    payload = published_asset_payload(workspace, "initial-condition")
    assert (payload / "inputs" / "initial_condition" / "vfield00000_0.dat").is_file()
    # The generator's own intermediate output is deliberately excluded from the
    # published object: only the staged field the solver consumes is an asset.
    assert not (payload / "inputs" / "initial_condition" / "initial_condition.generated.dat").exists()


def test_precompute_materializes_a_custom_ic_gen_on_staged_file_grid(tmp_path):
    """!
    @brief Verify precompute stages a file grid before invoking a custom script.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    workspace = make_workspace(tmp_path)
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    write_stretched_picgrid(workspace / "inputs" / "grids" / "grid.picgrid", dims=(3, 3, 3))
    config = workspace / "config" / "initial_conditions" / "initial_condition.cfg"
    config.write_text("custom script input\n", encoding="utf-8")
    script = write_sized_ic_generator(config.parent / "custom_ic.py")
    case_cfg["grid"] = {"mode": "file", "source_file": "inputs/grids/grid.picgrid"}
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {
            "field": "Ucat",
            "config_file": "config/initial_conditions/initial_condition.cfg",
            "script": "config/initial_conditions/custom_ic.py",
        }}}
    case_path = workspace / "config" / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    picurv.precompute_workflow(SimpleNamespace(case=str(case_path), only="all"))

    assert (published_asset_payload(workspace, "grid") / "inputs" / "grid" / "grid.run").is_file()
    staged = (
        published_asset_payload(workspace, "initial-condition")
        / "inputs" / "initial_condition" / "ufield00000_0.dat"
    )
    assert staged.is_file()
    assert len(read_petsc_vec_binary(staged)) == 4 * 4 * 4 * 3


def test_precompute_materializes_ic_gen_with_programmatic_grid(tmp_path):
    """!
    @brief Verify the standalone precompute command still refuses this combination.
    @details The standalone `picurv precompute` command cannot execute the C runtime, so a
             programmatic_c grid dependency is refused there even though `initial-condition`
             is itself precomputable; see @ref
             test_materialize_run_assets_stages_ic_gen_with_programmatic_grid for the path
             that legitimately runs this combination (`picurv run`, whose own solver builds
             the same grid moments later).
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    workspace = make_workspace(tmp_path)
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    config = workspace / "config" / "initial_conditions" / "ic.cfg"
    config.write_text("custom script input\n", encoding="utf-8")
    script = write_sized_ic_generator(config.parent / "custom_ic.py")
    case_cfg["grid"] = {
        "mode": "programmatic_c",
        "programmatic_settings": {
            "im": 2, "jm": 2, "km": 2,
            "xMins": 0.0, "xMaxs": 1.0,
            "yMins": 0.0, "yMaxs": 1.0,
            "zMins": 0.0, "zMaxs": 1.0,
            "rxs": 1.0, "rys": 1.0, "rzs": 1.0,
            "cgrids": 0,
        },
    }
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {"field": "Ucat", "config_file": "config/initial_conditions/ic.cfg", "script": "config/initial_conditions/custom_ic.py"}}}
    case_path = workspace / "config" / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    with pytest.raises(ValueError, match="cannot execute simulator-runtime providers"):
        picurv.precompute_workflow(SimpleNamespace(case=str(case_path), only="all"))


def test_materialize_run_assets_stages_ic_gen_with_programmatic_grid(tmp_path):
    """!
    @brief Verify picurv run's own asset staging bridges a programmatic_c grid for ic_gen.
    @details Unlike standalone precompute, a run legitimately depends on a programmatic_c
             grid: its own solver builds that grid moments later. materialize_run_assets
             passes precomputable_only=True so the runtime-C grid dependency does not trip
             the atomic refusal, and generate_picgrid_from_programmatic_settings bridges a
             transient grid.run for ic_gen to read while staging "initial-condition" - using
             the same formula as ComputeStretchedCoord in src/grid.c, so it matches what the
             solver independently builds. That bridge lives only in precompute_case_assets'
             own temporary build root and is never published or exposed into run_dir, since
             a programmatic_c grid is never a persisted asset in its own right;
             generate_solver_control_file writes run_dir's own copy separately, later in the
             same run, for the same reason.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    workspace = make_workspace(tmp_path)
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    config = workspace / "config" / "initial_conditions" / "ic.cfg"
    config.write_text("custom script input\n", encoding="utf-8")
    script = write_sized_ic_generator(config.parent / "custom_ic.py")
    case_cfg["grid"] = {
        "mode": "programmatic_c",
        "programmatic_settings": {
            "im": 2, "jm": 2, "km": 2,
            "xMins": 0.0, "xMaxs": 1.0,
            "yMins": 0.0, "yMaxs": 1.0,
            "zMins": 0.0, "zMaxs": 1.0,
            "rxs": 1.0, "rys": 1.0, "rzs": 1.0,
            "cgrids": 0,
        },
    }
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {"field": "Ucat", "config_file": "config/initial_conditions/ic.cfg", "script": "config/initial_conditions/custom_ic.py"}}}
    case_path = workspace / "config" / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")
    run_dir = workspace / "runs" / "demo_run"
    run_dir.mkdir(parents=True)

    picurv.materialize_run_assets(str(run_dir), case_cfg, str(case_path))

    # Exposed into the run itself, not just the workspace's published object - this is
    # what ReadFieldData actually reads at solve time.
    # im=jm=km=2 cells -> 3x3x3 nodes, staged with one dummy layer per axis like every
    # other field-storage vector (matching test_precompute_materializes_repository_ic_gen
    # _on_staged_file_grid's identical 3x3x3-node case).
    exposed_ic = run_dir / "inputs" / "initial_condition" / "ufield00000_0.dat"
    assert exposed_ic.is_file()
    assert len(read_petsc_vec_binary(exposed_ic)) == 4 * 4 * 4 * 3

    staged_ic = (
        published_asset_payload(workspace, "initial-condition")
        / "inputs" / "initial_condition" / "ufield00000_0.dat"
    )
    assert staged_ic.is_file()
    assert len(read_petsc_vec_binary(staged_ic)) == 4 * 4 * 4 * 3

    # The transient bridge grid used to build the IC lived only in
    # precompute_case_assets' own temporary build root, which is removed once that call
    # returns; a programmatic_c grid is never exposed into run_dir or published.
    assert not (run_dir / "inputs" / "grid").exists()

    grid_kind_dir = workspace / "assets" / "objects" / picurv.ASSET_KIND_DIRECTORIES["grid"]
    assert not grid_kind_dir.is_dir() or not any(grid_kind_dir.iterdir()), (
        "a programmatic_c grid must never be published as its own asset object"
    )


def write_canonical_picslice(path: Path, dims=(3, 3), start=1.0) -> Path:
    """!
    @brief Write a minimal canonical PICSLICE payload for inlet-profile tests.
    @param[in] path Filesystem path argument passed to `write_canonical_picslice()`.
    @param[in] dims Argument passed to `write_canonical_picslice()`.
    @param[in] start First scalar speed value.
    @return Value returned by `write_canonical_picslice()`.
    """
    n1, n2 = dims
    lines = ["PICSLICE", "1", f"{n1} {n2}"]
    for idx in range(n1 * n2):
        lines.append(f"{start + idx:.8e}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_executable(path: Path, content: str) -> Path:
    """!
    @brief Write a small executable script used by CLI subprocess tests.
    @param[in] path Filesystem path argument passed to the function.
    @param[in] content Script body argument passed to the function.
    @return Value returned by `write_executable()`.
    """
    path.write_text(content, encoding="utf-8")
    path.chmod(0o755)
    return path


def create_post_run_dir(tmp_path: Path, name: str = "existing_run", case_cfg=None, monitor_cfg=None):
    """!
    @brief Create a minimal run directory suitable for post-process CLI tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] name Argument passed to `create_post_run_dir()`.
    @param[in] case_cfg Optional case.yml payload override.
    @param[in] monitor_cfg Optional monitor.yml payload override.
    @return Value returned by `create_post_run_dir()`.
    """
    if case_cfg is None:
        case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    if monitor_cfg is None:
        monitor_cfg = yaml.safe_load((FIXTURES / "valid" / "monitor.yml").read_text(encoding="utf-8"))

    run_dir = tmp_path / name
    config_dir = run_dir / "config"
    logs_dir = run_dir / "logs"
    scheduler_dir = run_dir / "scheduler"
    dirs = (monitor_cfg.get("io", {}) or {}).get("directories", {}) or {}
    output_root = run_dir / dirs.get("output", "output")

    config_dir.mkdir(parents=True)
    logs_dir.mkdir()
    scheduler_dir.mkdir()
    output_root.mkdir(parents=True, exist_ok=True)

    (config_dir / "case.yml").write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")
    (config_dir / "monitor.yml").write_text(yaml.safe_dump(monitor_cfg, sort_keys=False), encoding="utf-8")
    (config_dir / f"{name}.control").write_text("# control placeholder\n", encoding="utf-8")
    return run_dir, case_cfg, monitor_cfg


def create_post_source_steps(
    run_dir: Path,
    monitor_cfg: dict,
    steps,
    include_particles: bool = False,
    eulerian_ext: str = "dat",
    particle_ext: str = "dat",
):
    """!
    @brief Materialize solver source artifacts for selected post-processing steps.
    @param[in] run_dir Argument passed to `create_post_source_steps()`.
    @param[in] monitor_cfg Argument passed to `create_post_source_steps()`.
    @param[in] steps Argument passed to `create_post_source_steps()`.
    @param[in] include_particles Argument passed to `create_post_source_steps()`.
    @param[in] eulerian_ext Argument passed to `create_post_source_steps()`.
    @param[in] particle_ext Argument passed to `create_post_source_steps()`.
    """
    del eulerian_ext, particle_ext
    dirs = (monitor_cfg.get("io", {}) or {}).get("directories", {}) or {}
    output_root = run_dir / dirs.get("output", "output")
    for step in steps:
        write_eulerian_checkpoint(
            output_root, step, content="0\n", include_particles=include_particles
        )


def create_post_outputs(
    run_dir: Path,
    post_cfg: dict,
    monitor_cfg: dict,
    euler_steps=(),
    particle_steps=(),
    stats_steps=(),
):
    """!
    @brief Materialize post-processed artifacts for selected steps.
    @param[in] run_dir Argument passed to `create_post_outputs()`.
    @param[in] post_cfg Argument passed to `create_post_outputs()`.
    @param[in] monitor_cfg Argument passed to `create_post_outputs()`.
    @param[in] euler_steps Argument passed to `create_post_outputs()`.
    @param[in] particle_steps Argument passed to `create_post_outputs()`.
    @param[in] stats_steps Argument passed to `create_post_outputs()`.
    """
    picurv = load_picurv_module()
    if not isinstance(post_cfg.get("_picurv_paths"), dict):
        post_cfg, _ = picurv.apply_canonical_post_paths(post_cfg, str(run_dir))
    io_cfg = post_cfg.get("io", {}) or {}
    output_dir = run_dir / io_cfg.get("output_directory", "viz")
    output_dir.mkdir(parents=True, exist_ok=True)

    for step in euler_steps:
        (output_dir / f"{io_cfg.get('output_filename_prefix', 'Field')}_{step:05d}.vts").write_text("vtk\n", encoding="utf-8")
    for step in particle_steps:
        (output_dir / f"{io_cfg.get('particle_filename_prefix', 'Particle')}_{step:05d}.vtp").write_text("vtp\n", encoding="utf-8")

    if stats_steps:
        for stats_path in picurv.get_post_statistics_output_artifacts(post_cfg, str(run_dir), monitor_cfg):
            stats_file = Path(stats_path)
            stats_file.parent.mkdir(parents=True, exist_ok=True)
            rows = ["step,value"] + [f"{step},1.0" for step in stats_steps]
            stats_file.write_text("\n".join(rows) + "\n", encoding="utf-8")


def set_checkpoint_time(run_dir: Path, step: int, physical_time: float):
    """!
    @brief Set a test checkpoint's authoritative time and refresh its commit marker.
    @param[in] run_dir Test run directory.
    @param[in] step Checkpoint step to update.
    @param[in] physical_time Physical time to record.
    @return None.
    """
    bundle = run_dir / "output" / "checkpoints" / f"step_{step:012d}"
    metadata = bundle / "checkpoint.meta"
    text = re.sub(
        r"(?m)^-checkpoint_time\s+\S+$",
        f"-checkpoint_time {physical_time:.17g}",
        metadata.read_text(encoding="utf-8"),
    )
    metadata.write_text(text, encoding="utf-8")
    (bundle / "COMMITTED").write_text(
        hashlib.sha256(metadata.read_bytes()).hexdigest() + "\n", encoding="ascii"
    )


def test_env_script_falls_back_to_package_entrypoint_when_bin_launcher_is_missing(tmp_path):
    """!
    @brief Test that sourcing `etc/picurv.sh` exposes the package entrypoint if `bin/picurv` is absent.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    repo = tmp_path / "repo"
    (repo / "etc").mkdir(parents=True)
    (repo / "bin").mkdir()
    (repo / "picurv_cli").mkdir()

    shutil.copy2(REPO_ROOT / "etc" / "picurv.sh", repo / "etc" / "picurv.sh")
    shutil.copy2(REPO_ROOT / "picurv_cli" / "picurv", repo / "picurv_cli" / "picurv")
    (repo / "picurv_cli" / "picurv").chmod(0o755)

    result = subprocess.run(
        [
            "bash",
            "-lc",
            "source etc/picurv.sh && command -v picurv && printf '%s\\n' \"$PICURV_DIR\"",
        ],
        cwd=str(repo),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    stdout_lines = result.stdout.strip().splitlines()
    assert stdout_lines == [str(repo / "picurv_cli" / "picurv"), str(repo.resolve())]


def test_make_conductor_creates_python_launcher():
    """!
    @brief Test that `make conductor` creates the managed-Python launcher.
    """
    result = subprocess.run(
        ["make", "conductor"],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    launcher = REPO_ROOT / "bin" / "picurv"
    assert launcher.exists()
    assert not launcher.is_symlink()
    content = launcher.read_text(encoding="utf-8")
    assert ".picurv-venv/bin/python" in content
    assert "PICURV_PYTHON" in content
    assert "unset PYTHONPATH" in content
    assert "PICURV_PYTHON_LD_LIBRARY_PATH" in content

    help_result = subprocess.run(
        [str(launcher), "-h"],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert help_result.returncode == 0, help_result.stdout + "\n" + help_result.stderr

    pull_help_result = subprocess.run(
        [str(launcher), "pull-source", "-h"],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert pull_help_result.returncode == 0, pull_help_result.stdout + "\n" + pull_help_result.stderr


def test_bootstrap_help_documents_python_environment_modes():
    """!
    @brief Test that bootstrap install help exposes venv and site-managed modes.
    """
    result = subprocess.run(
        [str(REPO_ROOT / "bootstrap_install.sh"), "--help"],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    for flag in (
        "--venv-dir",
        "--no-venv",
        "--python-bin",
        "--with-plotting",
        "--upgrade-pip",
        "--install-shell-hook",
        "--shell-rc",
    ):
        assert flag in result.stdout
    assert "matplotlib is installed by default" in result.stdout


def test_bootstrap_installs_matplotlib_in_default_python_dependency_set():
    """!
    @brief Test bootstrap includes matplotlib in every supported Python installation mode.
    """
    bootstrap = (REPO_ROOT / "bootstrap_install.sh").read_text(encoding="utf-8")

    assert bootstrap.count("PYTHON_PACKAGES=(pyyaml numpy packaging matplotlib)") == 2
    assert bootstrap.count('if [[ "${UPGRADE_PIP}" -eq 1 ]]') == 2
    assert bootstrap.count("-m pip install --upgrade pip") == 2
    assert "env -u PYTHONPATH PYTHONNOUSERSITE=1" in bootstrap
    assert "import yaml, numpy, packaging, matplotlib" in bootstrap


def test_launcher_prefers_managed_venv_python(tmp_path):
    """!
    @brief Test that the launcher uses the repo-local venv Python when present.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    subprocess.run(["make", "conductor"], cwd=str(REPO_ROOT), check=True, timeout=60)
    repo = tmp_path / "repo"
    (repo / "bin").mkdir(parents=True)
    (repo / "picurv_cli").mkdir()
    (repo / ".picurv-venv" / "bin").mkdir(parents=True)
    shutil.copy2(REPO_ROOT / "bin" / "picurv", repo / "bin" / "picurv")
    (repo / "bin" / "picurv").chmod(0o755)
    (repo / "picurv_cli" / "picurv").write_text("# placeholder\n", encoding="utf-8")
    (repo / ".picurv-python-env").write_text(
        "PICURV_PYTHON_LD_LIBRARY_PATH=/seed/python/lib\n",
        encoding="utf-8",
    )
    write_executable(
        repo / ".picurv-venv" / "bin" / "python",
        "#!/bin/sh\nprintf 'venv:%s:%s:%s\\n' \"${PYTHONPATH:-unset}\" \"${LD_LIBRARY_PATH:-unset}\" \"$*\"\n",
    )

    result = subprocess.run(
        [str(repo / "bin" / "picurv"), "alpha", "beta"],
        cwd=str(repo),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PYTHONPATH": "/module/python/packages"},
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    stdout_parts = result.stdout.strip().split(":", 3)
    assert stdout_parts[:3] == ["venv", "unset", "/seed/python/lib"]
    assert stdout_parts[3].endswith(f"{repo / 'picurv_cli' / 'picurv'} alpha beta")


def test_launcher_falls_back_to_picurv_python(tmp_path):
    """!
    @brief Test that the launcher can use PICURV_PYTHON when no managed venv exists.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    subprocess.run(["make", "conductor"], cwd=str(REPO_ROOT), check=True, timeout=60)
    repo = tmp_path / "repo"
    (repo / "bin").mkdir(parents=True)
    (repo / "picurv_cli").mkdir()
    fake_bin = tmp_path / "fake-bin"
    fake_bin.mkdir()
    fake_python = write_executable(
        fake_bin / "python",
        "#!/bin/sh\nprintf 'override:%s\\n' \"$*\"\n",
    )
    shutil.copy2(REPO_ROOT / "bin" / "picurv", repo / "bin" / "picurv")
    (repo / "bin" / "picurv").chmod(0o755)
    (repo / "picurv_cli" / "picurv").write_text("# placeholder\n", encoding="utf-8")

    result = subprocess.run(
        [str(repo / "bin" / "picurv"), "gamma"],
        cwd=str(repo),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PICURV_PYTHON": str(fake_python)},
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    assert result.stdout.strip() == f"override:{repo / 'picurv_cli' / 'picurv'} gamma"


def make_fake_scancel_env(tmp_path: Path):
    """!
    @brief Create a fake `scancel` executable and environment override for CLI tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `make_fake_scancel_env()`.
    """
    bin_dir = tmp_path / "fake-bin"
    bin_dir.mkdir()
    log_path = tmp_path / "scancel.log"
    write_executable(
        bin_dir / "scancel",
        "\n".join(
            [
                "#!/bin/sh",
                "printf '%s\\n' \"$*\" >> \"$SCANCEL_LOG_PATH\"",
                "exit \"${SCANCEL_EXIT_CODE:-0}\"",
            ]
        )
        + "\n",
    )
    return (
        {
            "PATH": str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
            "SCANCEL_LOG_PATH": str(log_path),
        },
        log_path,
    )


def make_fake_sbatch_env(tmp_path: Path, mode: str = "ok"):
    """!
    @brief Create a fake `sbatch` executable and environment override for direct module tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] mode Argument passed to `make_fake_sbatch_env()`.
    @return Value returned by `make_fake_sbatch_env()`.
    """
    bin_dir = tmp_path / "fake-bin"
    bin_dir.mkdir(exist_ok=True)
    log_path = tmp_path / "sbatch.log"
    write_executable(
        bin_dir / "sbatch",
        "\n".join(
            [
                "#!/bin/sh",
                "printf '%s\\n' \"$*\" >> \"$SBATCH_LOG_PATH\"",
                "if [ \"${SBATCH_MODE:-ok}\" = \"fail\" ]; then",
                "  printf '%s\\n' \"${SBATCH_ERROR_TEXT:-submit failed}\" >&2",
                "  exit \"${SBATCH_EXIT_CODE:-7}\"",
                "fi",
                "case \"$*\" in",
                "  *--dependency=afterok:*) job_id=\"${SBATCH_POST_JOB_ID:-1002}\" ;;",
                "  *) job_id=\"${SBATCH_SOLVE_JOB_ID:-1001}\" ;;",
                "esac",
                "if [ \"${SBATCH_MODE:-ok}\" = \"malformed\" ]; then",
                "  printf '%s\\n' \"${SBATCH_STDOUT_TEXT:-not a valid sbatch response}\"",
                "  exit 0",
                "fi",
                "printf 'Submitted batch job %s\\n' \"$job_id\"",
            ]
        )
        + "\n",
    )
    return (
        {
            "PATH": str(bin_dir) + os.pathsep + os.environ.get("PATH", ""),
            "SBATCH_LOG_PATH": str(log_path),
            "SBATCH_MODE": mode,
        },
        log_path,
    )


def create_summary_run_dir(
    tmp_path: Path,
    name: str = "demo_run",
    particle_console_output_frequency: int = 2,
    include_summary_logs: bool = True,
    include_particle_snapshot: bool = True,
) -> Path:
    """!
    @brief Create a run directory populated with summary-capable artifacts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] name Argument passed to `create_summary_run_dir()`.
    @param[in] particle_console_output_frequency Argument passed to `create_summary_run_dir()`.
    @param[in] include_summary_logs Argument passed to `create_summary_run_dir()`.
    @param[in] include_particle_snapshot Argument passed to `create_summary_run_dir()`.
    @return Value returned by `create_summary_run_dir()`.
    """
    run_dir = tmp_path / "runs" / name
    # Build the canonical run skeleton so summarize sees the same fixed topology a
    # real run has, including the analysis home the C runtime writes its CSVs to.
    load_picurv_module().ensure_run_layout(str(run_dir))
    config_dir = run_dir / "config"
    logs_dir = run_dir / "logs"
    scheduler_dir = run_dir / "scheduler"

    (config_dir / "monitor.yml").write_text(
        "\n".join(
            [
                "logging:",
                "  verbosity: INFO",
                "profiling:",
                "  timestep_output:",
                "    mode: selected",
                "    functions:",
                "      - AdvanceSimulation",
                "io:",
                "  data_output_frequency: 2",
                f"  particle_console_output_frequency: {particle_console_output_frequency}",
                "  particle_log_interval: 2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["models"]["physics"]["particles"]["count"] = 120
    (config_dir / "case.yml").write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")
    shutil.copy(FIXTURES / "valid" / "solver.yml", config_dir / "solver.yml")
    (run_dir / "manifest.json").write_text(
        json.dumps(
            {
                "run_id": name,
                "launch_mode": "local",
                "created_at": "2026-03-10T12:00:00",
            }
        ),
        encoding="utf-8",
    )

    if include_summary_logs:
        (logs_dir / "Continuity_Metrics.log").write_text(
            "\n".join(
                [
                    "Timestep   | Block  | Max Divergence     | Max Divergence Location ([k][j][i]=idx) | Poisson Source Imbalance | Total Flux In      | Total Flux Out     | Net Flux",
                    "------------------------------------------------------------------------------------------------------------------------------------------",
                    "10         | 0      | 1.0000000000e-03   | ([0][0][0] = 0)                         | 2.0000000000e-04   | 1.0000000000e+00   | 9.9000000000e-01   | 1.0000000000e-02",
                    "10         | 1      | -2.5000000000e-03  | ([1][0][1] = 9)                         | 1.5000000000e-04   | 1.0000000000e+00   | 9.8500000000e-01   | 1.5000000000e-02",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        (logs_dir / "Particle_Metrics.log").write_text(
            "\n".join(
                [
                    "Stage              | Timestep   | Total Ptls   | Lost       | Lost Total | Migrated   | Occupied Cells  | Imbalance  | Mig Passes",
                    "-------------------------------------------------------------------------------------------------------------------------------------------",
                    "AfterAdvection     | 10         | 120          | 2          | 7          | 5          | 40              | 1.25       | 2",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        (logs_dir / "Momentum_Solver_DualTime_Picard_Jameson_RK_History_Block_0.log").write_text(
            "Step: 10 | PseudoIter(k): 4 | dtau: 1.000000e-02 | cfl_eff: 2.5000 | |dUk|: 1.000000e-06 | |dUk|/|dU0|: 1.500000e-01 | |Rk|: 2.000000e-05 | |Rk|/|R0|: 3.000000e-02 | trial_ratio: 1.000000e+00 | status: accepted | dtau_after: 1.000000e-02 | cfl_eff_after: 2.5000\n",
            encoding="utf-8",
        )
        (logs_dir / "Poisson_Solver_Convergence_History_Block_0.log").write_text(
            "\n".join(
                [
                    "--- Convergence for Timestep 10, Block 0 ---",
                    "ts: 10    | block: 0  | iter: 7   | Unprecond Norm:  1.23456e-04 | True Norm:  7.89012e-05 | Rel Norm:  2.34567e-03",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        (logs_dir / "Profiling_Timestep_Summary.csv").write_text(
            "\n".join(
                [
                    "step,function,calls,step_time_s",
                    "10,AdvanceSimulation,1,0.400000",
                    "10,FlowSolver,1,0.300000",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    if include_particle_snapshot:
        (scheduler_dir / f"{name}_solver.log").write_text(
            "\n".join(
                [
                    "Particle states at step 8:",
                    "| Rank | PID | CellID | Position | Velocity | Weights |",
                    "| 0 | 101 | (1, 2, 2) | (0.0, 0.1, 0.2) | (0.5, 1.0, 1.5) | (0.4, 0.5, 0.6) |",
                    "| 1 | 102 | (4, 5, 5) | (0.3, 0.4, 0.5) | (0.0, 0.5, 0.0) | (0.7, 0.8, 0.9) |",
                    "",
                    "Particle states at step 10:",
                    "| Rank | PID | CellID | Position | Velocity | Weights |",
                    "| 0 | 101 | (1, 2, 3) | (0.1, 0.2, 0.3) | (1.0, 2.0, 2.0) | (0.5, 0.6, 0.7) |",
                    "| 1 | 102 | (4, 5, 6) | (0.4, 0.5, 0.6) | (0.0, 1.0, 0.0) | (0.8, 0.9, 1.0) |",
                    "| 1 | 103 | (4, 5, 6) | (0.7, 0.8, 0.9) | (0.5, 0.5, 0.5) | (1.1, 1.2, 1.3) |",
                    "",
                    "Progress: 10/100",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    return run_dir


def create_summary_continue_append_run_dir(tmp_path: Path, include_continuity: bool = True) -> Path:
    """!
    @brief Create a run directory whose append-only logs contain a restarted lower-step segment.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] include_continuity Whether to include Continuity_Metrics.log.
    @return Value returned by `create_summary_continue_append_run_dir()`.
    """
    run_dir = create_summary_run_dir(tmp_path, name="continued_run", include_summary_logs=False, include_particle_snapshot=False)
    logs_dir = run_dir / "logs"

    if include_continuity:
        (logs_dir / "Continuity_Metrics.log").write_text(
            "\n".join(
                [
                    "Timestep   | Block  | Max Divergence     | Max Divergence Location ([k][j][i]=idx) | Poisson Source Imbalance | Total Flux In      | Total Flux Out     | Net Flux",
                    "------------------------------------------------------------------------------------------------------------------------------------------",
                    "2055       | 0      | 9.0000000000e-01   | ([0][0][0] = 1)                         | 1.0000000000e-01   | 1.0000000000e+00   | 9.0000000000e-01   | 1.0000000000e-01",
                    "2422       | 0      | 8.0000000000e-01   | ([0][0][0] = 2)                         | 2.0000000000e-01   | 1.0000000000e+00   | 8.0000000000e-01   | 2.0000000000e-01",
                    "# Continuation from step 2054",
                    "2055       | 0      | 5.5000000000e-05   | ([1][1][1] = 2055)                      | 5.5000000000e-06   | 1.0000000000e+00   | 9.9990000000e-01   | 1.0000000000e-04",
                    "2055       | 1      | 6.5000000000e-05   | ([1][1][2] = 2056)                      | 6.5000000000e-06   | 1.0000000000e+00   | 9.9980000000e-01   | 2.0000000000e-04",
                    "2060       | 0      | 6.0000000000e-05   | ([1][1][3] = 2060)                      | 6.0000000000e-06   | 1.0000000000e+00   | 9.9970000000e-01   | 3.0000000000e-04",
                ]
            )
            + "\n",
            encoding="utf-8",
        )

    (logs_dir / "Particle_Metrics.log").write_text(
        "\n".join(
            [
                "Stage              | Timestep   | Total Ptls   | Lost       | Lost Total | Migrated   | Occupied Cells  | Imbalance  | Mig Passes",
                "-------------------------------------------------------------------------------------------------------------------------------------------",
                "AfterAdvection     | 2055       | 999          | 9          | 90         | 9          | 90              | 9.90       | 9",
                "AfterAdvection     | 2422       | 242          | 2          | 42         | 2          | 42              | 2.42       | 2",
                "# Continuation from step 2054",
                "AfterAdvection     | 2055       | 155          | 1          | 15         | 5          | 55              | 1.55       | 1",
                "AfterAdvection     | 2060       | 160          | 0          | 16         | 6          | 60              | 1.60       | 1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (logs_dir / "Momentum_Solver_Convergence_History_Block_0.log").write_text(
        "\n".join(
            [
                "Step: 2055 | PseudoIter(k): 10 | dtau: 1.000000e-01 | cfl_eff: 0.1000 | |dUk|: 1.000000e-01 | |dUk|/|dU0|: 1.000000e-01 | |Rk|: 1.000000e-01 | |Rk|/|R0|: 1.000000e-01 | trial_ratio: 1.000000e+00 | status: accepted | dtau_after: 1.000000e-01 | cfl_eff_after: 0.1000",
                "Step: 2422 | PseudoIter(k): 24 | dtau: 2.400000e-01 | cfl_eff: 0.2400 | |dUk|: 2.400000e-01 | |dUk|/|dU0|: 2.400000e-01 | |Rk|: 2.400000e-01 | |Rk|/|R0|: 2.400000e-01 | trial_ratio: 1.000000e+00 | status: accepted | dtau_after: 2.400000e-01 | cfl_eff_after: 0.2400",
                "# Continuation from step 2054",
                "Step: 2055 | PseudoIter(k): 55 | dtau: 5.500000e-01 | cfl_eff: 0.5500 | |dUk|: 5.500000e-05 | |dUk|/|dU0|: 5.500000e-05 | |Rk|: 5.500000e-05 | |Rk|/|R0|: 5.500000e-05 | trial_ratio: 1.000000e+00 | status: accepted | dtau_after: 5.500000e-01 | cfl_eff_after: 0.5500",
                "Step: 2060 | PseudoIter(k): 59 | dtau: 6.000000e-01 | cfl_eff: 0.6000 | |dUk|: 7.000000e-04 | |dUk|/|dU0|: 8.000000e-01 | |Rk|: 7.000000e-04 | |Rk|/|R0|: 1.200000e+00 | trial_ratio: 1.200000e+00 | status: rejected | dtau_after: 3.000000e-01 | cfl_eff_after: 0.3000",
                "Step: 2060 | PseudoIter(k): 60 | dtau: 3.000000e-01 | cfl_eff: 0.3000 | |dUk|: 6.000000e-05 | |dUk|/|dU0|: 6.000000e-05 | |Rk|: 6.000000e-05 | |Rk|/|R0|: 6.000000e-05 | trial_ratio: 1.000000e+00 | status: accepted | dtau_after: 6.000000e-01 | cfl_eff_after: 0.6000",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (logs_dir / "Poisson_Solver_Convergence_History_Block_0.log").write_text(
        "\n".join(
            [
                "ts: 2055    | block: 0  | iter: 10   | Unprecond Norm:  1.00000e-01 | True Norm:  1.00000e-01 | Rel Norm:  1.00000e-01",
                "ts: 2422    | block: 0  | iter: 24   | Unprecond Norm:  2.40000e-01 | True Norm:  2.40000e-01 | Rel Norm:  2.40000e-01",
                "# Continuation from step 2054",
                "ts: 2055    | block: 0  | iter: 55   | Unprecond Norm:  5.50000e-05 | True Norm:  5.50000e-05 | Rel Norm:  5.50000e-05",
                "ts: 2060    | block: 0  | iter: 60   | Unprecond Norm:  6.00000e-05 | True Norm:  6.00000e-05 | Rel Norm:  6.00000e-05",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (logs_dir / "Profiling_Timestep_Summary.csv").write_text(
        "\n".join(
            [
                "step,function,calls,step_time_s",
                "2055,AdvanceSimulation,1,9.000000",
                "2055,FlowSolver,1,8.000000",
                "2422,AdvanceSimulation,1,2.422000",
                "# Continuation from step 2054",
                "2055,AdvanceSimulation,1,0.550000",
                "2055,FlowSolver,1,0.440000",
                "2060,AdvanceSimulation,1,0.600000",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    (logs_dir / "solution_convergence.log").write_text(
        "\n".join(
            [
                "==================== Solution Convergence Log [mode: steady_deterministic] ====================",
                "step       | time               | mode                   | ref | u_abs_l2           | u_rel_l2           | p_abs_l2           | p_rel_l2           | mean_speed         | spd_ref            | spd_abs            | spd_rel            | mean_ke            | ke_ref             | ke_abs             | ke_rel",
                "----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------",
                "2055       | 2.0550000000e+00   | steady_deterministic   | yes | 9.0000000000e-01   | 9.0000000000e-01   | 9.0000000000e-01   | 9.0000000000e-01   | 9.0000000000e-01   | 0.0000000000e+00   | 9.0000000000e-01   | 9.0000000000e-01   | 9.0000000000e-01   | 0.0000000000e+00   | 9.0000000000e-01   | 9.0000000000e-01",
                "2422       | 2.4220000000e+00   | steady_deterministic   | yes | 2.4220000000e+00   | 2.4220000000e+00   | 2.4220000000e+00   | 2.4220000000e+00   | 2.4220000000e+00   | 0.0000000000e+00   | 2.4220000000e+00   | 2.4220000000e+00   | 2.4220000000e+00   | 0.0000000000e+00   | 2.4220000000e+00   | 2.4220000000e+00",
                "# Continuation from step 2054",
                "2055       | 2.0550000000e+00   | steady_deterministic   | yes | 5.5000000000e-05   | 5.5000000000e-05   | 5.5000000000e-05   | 5.5000000000e-05   | 5.5000000000e+00   | 0.0000000000e+00   | 5.5000000000e-05   | 5.5000000000e-05   | 5.5000000000e+00   | 0.0000000000e+00   | 5.5000000000e-05   | 5.5000000000e-05",
                "2060       | 2.0600000000e+00   | steady_deterministic   | yes | 6.0000000000e-05   | 6.0000000000e-05   | 6.0000000000e-05   | 6.0000000000e-05   | 6.0000000000e+00   | 0.0000000000e+00   | 6.0000000000e-05   | 6.0000000000e-05   | 6.0000000000e+00   | 0.0000000000e+00   | 6.0000000000e-05   | 6.0000000000e-05",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    return run_dir


def test_top_level_help_smoke():
    """!
    @brief Test that top level help smoke.
    """
    result = run_picurv(["--help"])
    assert result.returncode == 0
    assert "validate" in result.stdout
    assert "picurv cancel --run-dir runs/my_run --stage solve --graceful" in result.stdout
    assert "picurv summarize --run-dir runs/my_run --list-plot-series" in result.stdout
    assert "picurv summarize --run-dir runs/my_run --plot momentum.residual_norm --last 100" in result.stdout
    assert "Next commands:" in result.stdout


def test_top_level_version_smoke():
    """!
    @brief Test that top level version flags report the development version.
    """
    # release[.devN]+g<commit>[.dirty] - the dev distance is what distinguishes a
    # development build from the release it names.
    pattern = re.compile(r"^picurv \d+\.\d+\.\d+(\.dev\d+)?\+g[0-9a-f]{7,}(\.dirty)?$")
    for flag in ("-v", "--version"):
        result = run_picurv([flag])
        assert result.returncode == 0
        reported = result.stdout.strip()
        assert pattern.match(reported), reported


def test_run_help_smoke():
    """!
    @brief Test that run help smoke.
    """
    result = run_picurv(["run", "--help"])
    assert result.returncode == 0
    assert "--dry-run" in result.stdout
    assert "--format {text,json}" in result.stdout


def test_validate_help_smoke():
    """!
    @brief Test that validate help smoke.
    """
    result = run_picurv(["validate", "--help"])
    assert result.returncode == 0
    assert "--case" in result.stdout
    assert "--strict" in result.stdout


def test_validate_scatter_verification_example_smoke():
    """!
    @brief Test that the scatter verification example validates successfully.
    """
    result = run_picurv(
        [
            "validate",
            "--case",
            "examples/scatter_verification/scatter_verification.yml",
            "--solver",
            "examples/scatter_verification/Analytical-Verification-Scalar.yml",
            "--monitor",
            "examples/scatter_verification/Standard_Output.yml",
            "--post",
            "examples/scatter_verification/scatter_verification_analysis.yml",
        ]
    )
    assert result.returncode == 0


def test_sweep_scatter_verification_fixed_ppc_no_submit_smoke(tmp_path):
    """!
    @brief Test that the fixed-PPC scatter study stages successfully with --no-submit.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    _ = tmp_path
    result = run_picurv(
        [
            "sweep",
            "--study",
            "examples/scatter_verification/fixed_ppc_grid_study.yml",
            "--cluster",
            str(FIXTURES / "valid" / "cluster.yml"),
            "--no-submit",
        ]
    )
    assert result.returncode == 0
    summary_lines = [line for line in result.stdout.splitlines() if "Study directory :" in line]
    assert summary_lines
    study_dir = Path(summary_lines[-1].split(":", 1)[1].strip())
    assert (study_dir / "scheduler" / "case_index.tsv").is_file()
    shutil.rmtree(study_dir)


def test_summarize_help_smoke():
    """!
    @brief Test that summarize help smoke.
    """
    result = run_picurv(["summarize", "--help"])
    assert result.returncode == 0
    assert "--run-dir" in result.stdout
    assert "--snapshot-rows" in result.stdout
    assert "--list-plot-series" in result.stdout
    assert "--list-series" not in result.stdout
    assert "--plot PLOT_SERIES" in result.stdout
    assert "--plot-output PLOT_OUTPUT" in result.stdout
    assert "--linear-y" in result.stdout


def test_submit_help_smoke():
    """!
    @brief Test that submit help smoke.
    """
    result = run_picurv(["submit", "--help"])
    assert result.returncode == 0
    assert "--run-dir" in result.stdout
    assert "--study-dir" in result.stdout
    assert "--force" in result.stdout


def test_sweep_help_smoke():
    """!
    @brief Test that sweep help smoke.
    """
    result = run_picurv(["sweep", "--help"])
    assert result.returncode == 0
    assert "--study" in result.stdout
    assert "--cluster" in result.stdout
    assert "--no-submit" in result.stdout
    assert "--study-dir" in result.stdout
    assert "--continue" in result.stdout
    assert "--reaggregate" in result.stdout
    assert "parameter_sets" in result.stdout


def test_cancel_help_smoke():
    """!
    @brief Test that cancel help smoke.
    """
    result = run_picurv(["cancel", "--help"])
    assert result.returncode == 0
    assert "--run-dir" in result.stdout
    assert "--stage {all,solve,post-process}" in result.stdout
    assert "--dry-run" in result.stdout
    assert "--graceful" in result.stdout
    assert "latest safe off-cadence step" in result.stdout


def test_removed_selector_aliases_are_rejected():
    """!
    @brief Test that removed selector aliases are rejected.
    """
    picurv = load_picurv_module()

    rejected = [
        (picurv.normalize_momentum_solver_type, "DUALTIME_PICARD_JAMESON_RK"),
        (picurv.normalize_momentum_solver_type, "Dual Time NK Arnoldi"),
        (picurv.normalize_particle_init_mode, "2"),
        (picurv.normalize_statistics_task, "ComputeMSD"),
    ]

    for func, value in rejected:
        try:
            func(value)
        except ValueError:
            continue
        raise AssertionError(f"{func.__name__} unexpectedly accepted deprecated input {value!r}")


def test_retired_surface_edges_init_mode_names_its_replacements():
    """!
    @brief Test that the retired SurfaceEdges seeding mode is refused with its replacements named.
    """
    picurv = load_picurv_module()

    with pytest.raises(ValueError, match="'SurfaceEdges' is retired.*'Surface'.*'PointSource'"):
        picurv.normalize_particle_init_mode("SurfaceEdges")


def test_momentum_solver_jameson_name_accepts_rk4_compatibility_alias():
    """!
    @brief Test the canonical Jameson name and deprecated RK4 display alias normalize identically.
    """
    picurv = load_picurv_module()

    assert picurv.normalize_momentum_solver_type("Dual Time Picard Jameson RK") == "DUALTIME_PICARD_JAMESON_RK"
    assert picurv.normalize_momentum_solver_type("Dual Time Picard RK4") == "DUALTIME_PICARD_JAMESON_RK"


def test_momentum_solver_newton_krylov_uses_canonical_runtime_value():
    """! @brief Newton Krylov normalizes to the version-one C parser value. """
    picurv = load_picurv_module()

    assert picurv.normalize_momentum_solver_type("Newton Krylov") == "newton_krylov"


def test_newton_krylov_eisenstat_walker_controls_are_structured():
    """! @brief Every PETSc Eisenstat--Walker control maps through solver YAML. """
    picurv = load_picurv_module()
    cfg = {
        "nonlinear_solver": {
            "eisenstat_walker": {
                "enabled": True,
                "version": 3,
                "initial_relative_tolerance": 0.3,
                "maximum_relative_tolerance": 0.9,
                "gamma": 0.8,
                "exponent": 1.5,
                "safeguard_exponent": 1.7,
                "safeguard_threshold": 0.1,
            }
        }
    }

    normalized = picurv.validate_newton_krylov_config(cfg)
    ew = normalized["nonlinear_solver"]["eisenstat_walker"]
    assert ew["version"] == 3
    assert ew["safeguard_threshold"] == 0.1


@pytest.mark.parametrize("version", [0, 5, True])
def test_newton_krylov_rejects_invalid_eisenstat_walker_version(version):
    """!
    @brief EW versions outside PETSc's supported range are rejected.
    @param[in] version Parametrized invalid PETSc EW version.
    """
    picurv = load_picurv_module()
    with pytest.raises(ValueError, match="version must be one of"):
        picurv.validate_newton_krylov_config({
            "nonlinear_solver": {
                "eisenstat_walker": {
                    "enabled": True,
                    "version": version,
                },
            }
        })


def test_picgrid_validation_requires_canonical_header(tmp_path):
    """!
    @brief Test that picgrid validation requires canonical header.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    source = tmp_path / "legacy.grid"
    source.write_text("1\n3 3 3\n0 0 0\n", encoding="utf-8")
    dest = tmp_path / "out.picgrid"

    try:
        picurv.validate_and_nondimensionalize_picgrid(str(source), str(dest), 1.0)
    except ValueError as exc:
        assert "PICGRID header" in str(exc)
    else:
        raise AssertionError("Headerless grid file unexpectedly passed validation.")


def test_picslice_validation_stages_solver_scale_profile(tmp_path):
    """!
    @brief Test that PICSLICE validation stages nondimensionalized scalar speeds.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    source = write_canonical_picslice(tmp_path / "inlet.picslice", dims=(2, 3), start=2.0)
    dest = tmp_path / "staged.picslice"

    summary = picurv.validate_and_nondimensionalize_picslice(str(source), str(dest), 2.0, expected_dims=(2, 3))

    assert summary["dims"] == (2, 3)
    lines = dest.read_text(encoding="utf-8").splitlines()
    assert lines[:3] == ["PICSLICE", "1", "2 3"]
    assert lines[3] == "1.00000000e+00"
    assert lines[-1] == "3.50000000e+00"


def test_picslice_validation_rejects_bad_shape_and_values(tmp_path):
    """!
    @brief Test malformed PICSLICE profile rejection paths.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    dest = tmp_path / "out.picslice"

    bad_magic = tmp_path / "bad_magic.picslice"
    bad_magic.write_text("PICGRID\n1\n2 2\n1\n2\n3\n4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="PICSLICE header"):
        picurv.validate_and_nondimensionalize_picslice(str(bad_magic), str(dest), 1.0, expected_dims=(2, 2))

    bad_frame = tmp_path / "bad_frame.picslice"
    bad_frame.write_text("PICSLICE\n2\n2 2\n1\n2\n3\n4\n", encoding="utf-8")
    with pytest.raises(ValueError, match="positive time between them"):
        picurv.validate_and_nondimensionalize_picslice(str(bad_frame), str(dest), 1.0, expected_dims=(2, 2))

    negative = tmp_path / "negative.picslice"
    negative.write_text("PICSLICE\n1\n1 1\n-1\n", encoding="utf-8")
    with pytest.raises(ValueError, match="nonnegative"):
        picurv.validate_and_nondimensionalize_picslice(str(negative), str(dest), 1.0, expected_dims=(1, 1))

    wrong_dims = write_canonical_picslice(tmp_path / "wrong_dims.picslice", dims=(2, 2))
    with pytest.raises(ValueError, match="dimension mismatch"):
        picurv.validate_and_nondimensionalize_picslice(str(wrong_dims), str(dest), 1.0, expected_dims=(2, 3))


def test_prescribed_profile_sources_accept_script_override():
    """!
    @brief Test generated and field-sliced profile sources retain optional script overrides.
    """
    picurv = load_picurv_module()
    field_slice = picurv._normalize_profile_source(
        {
            "type": "field_slice",
            "script": "tools/custom_profile.py",
            "field_file": "old/ufield.dat",
            "grid_file": "old/grid.run",
            "velocity_scale": 1.0,
            "slice": {"face": "+Zeta"},
        },
        "source",
    )

    assert field_slice["script"] == "tools/custom_profile.py"


def read_petsc_vec_binary(path: Path):
    """!
    @brief Read the minimal PETSc real64 Vec format used by generator tests.
    @param[in] path PETSc binary path.
    @return Flat tuple of scalar values.
    """
    data = path.read_bytes()
    word = petsc_index_bytes()
    class_id, count = struct.unpack(">ii" if word == 4 else ">qq", data[:2 * word])
    assert class_id == 1211214
    assert len(data) == 2 * word + count * 8
    return struct.unpack(">" + "d" * count, data[2 * word:])


def test_profile_gen_field_slice_cli_projects_ucat_to_picslice(tmp_path):
    """!
    @brief Test profile.gen field-slice extracts positive normal speeds from Ucat.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(3, 3, 3))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(4):
        for _j in range(4):
            for _i in range(4):
                values.extend([0.0, 0.0, 4.0])
    field = write_petsc_vec_binary(tmp_path / "ufield00010_0.dat", values)
    output = tmp_path / "slice.picslice"

    result = subprocess.run(
        [
            sys.executable,
            str(PROFILE_GEN),
            "field-slice",
            "--output",
            str(output),
            "--field-file",
            str(field),
            "--source-grid",
            str(grid),
            "--target-grid",
            str(grid),
            "--slice-face=+Zeta",
            "--target-face=-Zeta",
            "--orientation",
            "opposite",
            "--velocity-scale",
            "2.0",
            "--expected-dims",
            "2",
            "2",
            *petsc_index_args(),
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    summary = json.loads(result.stdout.strip().splitlines()[-1])
    assert summary["generator"] == "field_slice"
    assert summary["dims"] == [2, 2]
    assert summary["normal_dot"] == pytest.approx(-1.0)
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[:3] == ["PICSLICE", "1", "2 2"]
    assert [float(value) for value in lines[3:]] == pytest.approx([8.0, 8.0, 8.0, 8.0])


def test_profile_gen_field_slice_cli_records_velocities_over_time(tmp_path):
    """!
    @brief Test profile.gen writes one frame per field file with Cartesian velocities, reversed flow included.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(3, 3, 3))
    fields = [str(write_petsc_vec_binary(tmp_path / f"frame{w}.dat", [1.0, -2.0, float(w)] * 4 ** 3)) for w in (3, -5)]
    output = tmp_path / "recording.picslice"

    result = subprocess.run(
        [
            sys.executable,
            str(PROFILE_GEN),
            "field-slice",
            "--output",
            str(output),
            "--field-file",
            *fields,
            "--components",
            "cartesian",
            "--frame-interval",
            "0.5",
            "--source-grid",
            str(grid),
            "--target-grid",
            str(grid),
            "--slice-face=+Zeta",
            "--target-face=-Zeta",
            "--velocity-scale",
            "2.0",
            *petsc_index_args(),
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    summary = json.loads(result.stdout.strip().splitlines()[-1])
    assert summary["frames"] == 2 and summary["components"] == "cartesian"
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[:3] == ["PICSLICE", "2", "2 2 3 0.5"]
    assert [float(v) for v in lines[3].split()] == pytest.approx([2.0, -4.0, 6.0])
    assert [float(v) for v in lines[7].split()] == pytest.approx([2.0, -4.0, -10.0])


def test_a_recording_reads_frames_imported_by_reference(tmp_path):
    """!
    @brief Test a workspace recording: frames imported by reference resolve through the pattern to their files.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    precursor = tmp_path / "precursor"
    precursor.mkdir()
    grid = write_canonical_picgrid(precursor / "grid.picgrid", dims=(3, 3, 3))
    workspace = tmp_path / "workspace"
    (workspace / "config").mkdir(parents=True)
    (workspace / ".picurv-workspace.yml").write_text("schema_version: 1\n", encoding="utf-8")
    picurv.import_workspace_input(str(workspace), "grid", str(grid), name="precursor.picgrid", mode="reference")
    for step, w in ((10, 3.0), (20, 5.0)):
        frame = write_petsc_vec_binary(precursor / f"Ucat_{step}.dat", [0.0, 0.0, w] * 4 ** 3)
        picurv.import_workspace_input(str(workspace), "reference-field", str(frame), name=f"Ucat_{step:012d}.dat", mode="reference")

    source = picurv._normalize_profile_source({
        "type": "field_slice",
        "field_files": {"pattern": "inputs/reference_fields/Ucat_{step:012d}.dat.reference.yml", "first": 10, "last": 20, "every": 10},
        "frame_interval": 0.5,
        "grid_file": "inputs/grids/precursor.picgrid.reference.yml",
        "velocity_scale": 1.0,
        "slice": {"face": "+Zeta"},
    }, "src")
    output = workspace / "recording.picslice"
    summary = picurv.generate_field_slice_picslice(
        str(output), (2, 2), source, str(grid), "-Zeta", 0, str(workspace / "config" / "case.yml"))

    assert summary["frames"] == 2
    lines = output.read_text(encoding="utf-8").splitlines()
    assert lines[:3] == ["PICSLICE", "2", "2 2 1 0.5"]
    assert [float(value) for value in lines[3:]] == pytest.approx([3.0] * 4 + [5.0] * 4)


def test_profile_gen_field_slice_cli_supports_axis_index_selector(tmp_path):
    """!
    @brief Test explicit axis/index field-slice selection.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(3, 3, 3))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(4):
        for _j in range(4):
            for _i in range(4):
                values.extend([3.0, 0.0, 0.0])
    field = write_petsc_vec_binary(tmp_path / "ufield00010_0.dat", values)
    output = tmp_path / "slice_axis.picslice"

    result = subprocess.run(
        [
            sys.executable,
            str(PROFILE_GEN),
            "field-slice",
            "--output",
            str(output),
            "--field-file",
            str(field),
            "--source-grid",
            str(grid),
            "--target-grid",
            str(grid),
            "--slice-axis",
            "Xi",
            "--slice-index",
            "2",
            "--slice-normal=+Xi",
            "--target-face=-Xi",
            "--orientation",
            "opposite",
            "--velocity-scale",
            "1.0",
            "--expected-dims",
            "2",
            "2",
            *petsc_index_args(),
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert [float(value) for value in output.read_text(encoding="utf-8").splitlines()[3:]] == pytest.approx(
        [3.0, 3.0, 3.0, 3.0]
    )


def test_profile_gen_field_slice_rejects_bad_orientation_sign(tmp_path):
    """!
    @brief Test field_slice rejects profiles whose flow sign conflicts with orientation.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(3, 3, 3))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(4):
        for _j in range(4):
            for _i in range(4):
                values.extend([0.0, 0.0, -1.0])
    field = write_petsc_vec_binary(tmp_path / "ufield00010_0.dat", values)

    result = subprocess.run(
        [
            sys.executable,
            str(PROFILE_GEN),
            "field-slice",
            "--output",
            str(tmp_path / "bad.picslice"),
            "--field-file",
            str(field),
            "--source-grid",
            str(grid),
            "--target-grid",
            str(grid),
            "--slice-face=+Zeta",
            "--target-face=-Zeta",
            "--orientation",
            "opposite",
            "--velocity-scale",
            "1.0",
            *petsc_index_args(),
        ],
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 1
    assert "negative normal speeds" in result.stderr


def test_inlet_profile_bcs_generation_stages_source_file(tmp_path):
    """!
    @brief Test a prescribed_velocity profile source uses existing bcs.run generation with staged source_file.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    profile = write_canonical_picslice(tmp_path / "inlet.picslice", dims=(8, 8), start=2.0)
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {"type": "file", "path": str(profile)},
    }
    run_dir = tmp_path / "run"
    config_dir = run_dir / "config"
    config_dir.mkdir(parents=True)
    case_path = config_dir / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    generated = picurv.generate_multi_block_bcs(
        str(run_dir), "unit", case_cfg, {"Case": str(case_path), "Solver": "solver.yml", "Monitor": "monitor.yml"}
    )

    assert len(generated) == 1
    bcs_text = Path(generated[0]).read_text(encoding="utf-8")
    assert "prescribed_velocity" in bcs_text
    assert "source_file=" in bcs_text
    staged = run_dir / "inputs" / "inlet_profiles" / "inlet_profile_block0_negZeta.picslice"
    assert staged.is_file()
    staged_lines = staged.read_text(encoding="utf-8").splitlines()
    assert staged_lines[:3] == ["PICSLICE", "1", "8 8"]
    assert staged_lines[3] == "2.00000000e+00"


def test_inlet_profile_profile_dims_match_cell_counts():
    """!
    @brief Test a prescribed_velocity profile source profile dimensions use face cell counts, not trimmed interior counts.
    """
    picurv = load_picurv_module()

    assert picurv._bc_profile_expected_dims("-Zeta", (65, 65, 1025)) == (64, 64)
    assert picurv._bc_profile_expected_dims("+Xi", (65, 65, 1025)) == (1024, 64)
    assert picurv._bc_profile_expected_dims("-Eta", (65, 65, 1025)) == (1024, 64)


def test_inlet_profile_bcs_generation_materializes_field_slice_source(tmp_path):
    """!
    @brief Test field_slice inlet profiles are sliced and staged for bcs.run.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(9, 9, 9))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(10):
        for _j in range(10):
            for _i in range(10):
                values.extend([0.0, 0.0, 6.0])
    field = write_petsc_vec_binary(tmp_path / "ufield00010_0.dat", values)
    case_cfg["grid"] = {"mode": "file", "source_file": str(grid)}
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {
                "type": "field_slice",
                "field_file": str(field),
                "grid_file": str(grid),
                "velocity_scale": 0.5,
                "slice": {"face": "+Zeta", "orientation": "opposite"},
            },
    }
    run_dir = tmp_path / "run"
    config_dir = run_dir / "config"
    config_dir.mkdir(parents=True)
    case_path = config_dir / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    generated = picurv.generate_multi_block_bcs(
        str(run_dir), "unit", case_cfg, {"Case": str(case_path), "Solver": "solver.yml", "Monitor": "monitor.yml"}
    )

    bcs_text = Path(generated[0]).read_text(encoding="utf-8")
    assert "prescribed_velocity" in bcs_text
    assert "source_file=" in bcs_text
    profile_dir = run_dir / "inputs" / "inlet_profiles"
    sliced = profile_dir / "inlet_profile_block0_negZeta.sliced.dimensional.picslice"
    staged = profile_dir / "inlet_profile_block0_negZeta.picslice"
    assert sliced.is_file()
    assert staged.is_file()
    info = (profile_dir / "profile.info").read_text(encoding="utf-8")
    assert "generator = field_slice" in info
    assert "orientation = opposite" in info
    staged_lines = staged.read_text(encoding="utf-8").splitlines()
    assert staged_lines[:3] == ["PICSLICE", "1", "8 8"]
    assert float(staged_lines[3]) == pytest.approx(3.0)


def test_inlet_profile_rejects_unsupported_source_type():
    """!
    @brief Test a prescribed_velocity profile source rejects unknown source types during validation.
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {"type": "unknown", "path": "old.dat"},
    }

    with pytest.raises(ValueError, match="type must be 'file' or 'field_slice'"):
        picurv.validate_and_prepare_boundary_conditions(case_cfg)


def test_particle_policy_defaults_by_handler_and_accepts_overrides():
    """!
    @brief Walls default to reflecting particles, inlets and outlets to removing them, and a BC entry may override either.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    prepared = picurv.validate_and_prepare_boundary_conditions(case_cfg)[0]
    policies = {bc["face"]: bc["params"]["particle_policy"] for bc in prepared}
    assert policies == {"-Xi": "reflect", "+Xi": "reflect", "-Eta": "reflect", "+Eta": "reflect",
                        "-Zeta": "remove", "+Zeta": "remove"}

    case_cfg["boundary_conditions"][0]["particle_policy"] = "remove"
    case_cfg["boundary_conditions"][5]["particle_policy"] = "Reflect"
    prepared = picurv.validate_and_prepare_boundary_conditions(case_cfg)[0]
    assert prepared[0]["params"]["particle_policy"] == "remove"
    assert prepared[5]["params"]["particle_policy"] == "reflect"


def test_particle_policy_rejects_unknown_values_and_mismatched_wrap():
    """!
    @brief An unknown policy is refused; PERIODIC faces default to and accept only `wrap`, and only they accept it.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["boundary_conditions"][0]["particle_policy"] = "absorb"
    with pytest.raises(ValueError, match="Unsupported particle_policy 'absorb'"):
        picurv.validate_and_prepare_boundary_conditions(case_cfg)

    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    for idx, face in ((0, "-Xi"), (1, "+Xi")):
        case_cfg["boundary_conditions"][idx] = {"face": face, "type": "PERIODIC", "handler": "geometric"}
    prepared = picurv.validate_and_prepare_boundary_conditions(case_cfg)[0]
    assert prepared[0]["params"]["particle_policy"] == "wrap"
    case_cfg["boundary_conditions"][0]["particle_policy"] = "reflect"
    with pytest.raises(ValueError, match="does not fit a PERIODIC face"):
        picurv.validate_and_prepare_boundary_conditions(case_cfg)

    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["boundary_conditions"][2]["particle_policy"] = "wrap"
    with pytest.raises(ValueError, match="does not fit a WALL face"):
        picurv.validate_and_prepare_boundary_conditions(case_cfg)


def test_validate_valid_configs_pass():
    """!
    @brief Test that validate valid configs pass.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "validate",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--cluster",
            str(valid / "cluster.yml"),
            "--study",
            str(valid / "study.yml"),
        ]
    )
    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_refuses_a_rank_layout_the_coarsest_multigrid_level_cannot_hold(tmp_path):
    """!
    @brief validate reports the multigrid layout abort that run --dry-run reports, without a cluster profile.
    @details Eight ranks on the fixture's 8-cell i axis (k is semi-coarsened) leave each rank fewer points than the
             stencil width at the coarsest level; with no process count only the per-axis
             check applies, and it is enough to refuse.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_path.write_text(case_text.replace("grid:\n", "grid:\n  da_processors_x: 8\n", 1), encoding="utf-8")
    result = run_picurv(["validate", "--case", str(case_path), "--solver", str(valid / "solver.yml"),
                         "--monitor", str(valid / "monitor.yml")])
    assert result.returncode != 0
    assert "grid.da_processors_x = 8 is too many ranks" in result.stdout + result.stderr


def test_validate_stability_mode_ic_in_2d_needs_i_as_the_normal_axis(tmp_path):
    """!
    @brief 2D mode freezes the i velocity, so the eigenmodes and noise must lie in the j-k plane.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    valid = FIXTURES / "valid"
    case = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case["models"].setdefault("physics", {})["dimensionality"] = "2D"
    case["boundary_conditions"] = (
        [{"face": f, "type": "PERIODIC", "handler": "geometric"} for f in ("-Xi", "+Xi", "-Zeta", "+Zeta")]
        + [{"face": f, "type": "WALL", "handler": "noslip"} for f in ("-Eta", "+Eta")])

    def validate(streamwise_axis, cross_axis):
        """!
        @brief Validate the fixture with a stability-mode IC on the given axes.
        @param[in] streamwise_axis Streamwise axis of the modes.
        @param[in] cross_axis Cross-stream axis of the base profile.
        @return Completed validate process.
        """
        case["properties"]["initial_conditions"] = {"source": {"generator": "stability_mode_velocity", "params": {"streamwise_axis": streamwise_axis, "cross_axis": cross_axis,
                       "base_profile": f"0.5*tanh({ {'i': 'x', 'j': 'y', 'k': 'z'}[cross_axis] })",
                       "modes": [{"harmonic": 1, "amplitude": 0.01}],
                       "noise": {"rms": 0.01, "planar": True}}}}
        path = tmp_path / "case.yml"
        path.write_text(yaml.safe_dump(case), encoding="utf-8")
        return run_picurv(["validate", "--case", str(path), "--solver", str(valid / "solver.yml"),
                           "--monitor", str(valid / "monitor.yml")])

    accepted = validate("k", "j")
    assert accepted.returncode == 0, accepted.stdout + accepted.stderr
    refused = validate("i", "j")
    assert refused.returncode != 0
    assert "needs i as the normal axis" in refused.stdout + refused.stderr


def test_help_runs_no_git_and_version_does(tmp_path):
    """!
    @brief The build identity is resolved lazily: `--help` never runs git, `--version` does.
    @details On a cold network filesystem each git call costs seconds, which import-time
             resolution charged to every command.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    marker = tmp_path / "git_called"
    fake = tmp_path / "bin" / "git"
    fake.parent.mkdir()
    real_git = shutil.which("git")
    fake.write_text(f'#!/bin/sh\necho "$@" >> "{marker}"\nexec "{real_git}" "$@"\n', encoding="utf-8")
    fake.chmod(0o755)
    env = {"PATH": f"{fake.parent}{os.pathsep}{os.environ['PATH']}"}
    assert run_picurv(["--help"], env=env).returncode == 0
    assert not marker.exists()
    version = run_picurv(["--version"], env=env)
    assert version.returncode == 0 and version.stdout.startswith("picurv 0.")
    assert "describe" in marker.read_text(encoding="utf-8")


def test_binary_identity_is_read_from_its_stamp_without_running_it(tmp_path):
    """!
    @brief A stamped executable's identity comes from its bytes; it is never started.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    binary = tmp_path / "simulator"
    # Not a runnable program: executing it would fail, so a result proves it was not run.
    binary.write_bytes(b"\x7fELF-not-really\0PICURV_BUILD:1.2.3 0123456789abcdef0123 true\0"
                       b"PICURV_PETSC_BUILD:petsc 3.20.3 optimized arch-x /opt/petsc\0")
    binary.chmod(0o755)
    identity = picurv.read_binary_build_identity(str(binary))
    assert identity["available"] and identity["identity_source"] == "stamp"
    assert identity["build_id"] == "1.2.3+g0123456789ab.dirty"
    assert identity["version_line"] == ("simulator 1.2.3+g0123456789ab.dirty\n"
                                        "petsc 3.20.3 optimized arch-x /opt/petsc")
    assert identity["petsc"]["version"] == "3.20.3"


@pytest.mark.parametrize("name", ["simulator", "postprocessor"])
def test_stamped_identity_matches_what_the_built_binary_prints(name):
    """!
    @brief The stamp reproduces `--version` exactly, which the job-start identity check compares.
    @param[in] name Executable name.
    @return None.
    """
    executable = REPO_ROOT / "bin" / name
    if not executable.exists():
        pytest.skip(f"{name} is not built")
    picurv = load_picurv_module()
    stamped = picurv._read_binary_build_stamp(str(executable))
    if stamped is None:
        pytest.skip(f"{name} predates the build stamp")
    printed = subprocess.run([str(executable), "--version"], text=True, capture_output=True,
                             timeout=60, check=False).stdout.strip()
    assert stamped["version_line"] == printed


def test_source_identity_from_one_describe_and_the_untagged_fallback(monkeypatch):
    """!
    @brief `git describe --long --dirty` alone gives commit, distance and dirty state; without
           the tag the commit, status and commit count are read instead.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    commit = "ab" * 20
    calls = []

    def tagged(*arguments):
        """!
        @brief Answer git as a checkout 7 commits past a tagged release with local edits.
        @param[in] arguments Git arguments.
        @return Simulated output.
        """
        calls.append(arguments[0])
        return f"v2.0.0-7-g{commit}-dirty" if arguments[0] == "describe" else None

    monkeypatch.setattr(picurv, "_git_output", tagged)
    identity = picurv._source_build_identity("2.0.0")
    assert calls == ["describe"]
    assert identity["build_id"] == f"2.0.0.dev7+g{commit[:12]}.dirty"
    assert identity["git_commit"] == commit and identity["dirty"] and not identity["released"]

    answers = {"describe": None, "rev-parse": commit, "status": "", "rev-list": "40"}
    monkeypatch.setattr(picurv, "_git_output", lambda *arguments: answers[arguments[0]])
    untagged = picurv._source_build_identity("2.0.0")
    assert untagged["build_id"] == f"2.0.0.dev40+g{commit[:12]}"
    assert untagged["dirty"] is False


def test_validate_zero_mode_case_allows_omitting_velocity_components(tmp_path):
    """!
    @brief Test that validate zero mode case allows omitting velocity components.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_zero.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace(
        '    mode: generated\n    generator: constant\n    params:\n      u_physical: 0.0\n      v_physical: 0.0\n      w_physical: 1.0\n',
        '    mode: generated\n    generator: zero\n',
    )
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_poiseuille_peak_velocity_option_passes_with_unique_inlet_axis(tmp_path):
    """!
    @brief Test that validate poiseuille peak velocity option passes with unique inlet axis.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_poiseuille_peak.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace(
        '    mode: generated\n    generator: constant\n    params:\n      u_physical: 0.0\n      v_physical: 0.0\n      w_physical: 1.0\n',
        '    mode: generated\n    generator: poiseuille\n    params:\n      peak_velocity_physical: 1.25\n',
    )
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_initial_condition_mode_must_be_explicit(tmp_path):
    """!
    @brief Test that validate initial condition mode must be explicit.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_missing_mode.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace('    source: {components: cartesian, expression: {w: 1.0}}\n', '    constraints: {scale: 1.0}\n')
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 1
    assert "properties.initial_conditions.source" in result.stderr


def test_validate_constant_curvilinear_with_inlet_needs_no_flow_direction(tmp_path):
    """!
    @brief Test that curvilinear Constant IC passes when inlet provides flow direction.
    @details velocity_physical alone is sufficient when an INLET face exists.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_curv_inlet.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace(
        '    mode: generated\n    generator: constant\n    params:\n      u_physical: 0.0\n      v_physical: 0.0\n      w_physical: 1.0\n',
        '    mode: generated\n    generator: streamwise_constant\n    params:\n      velocity_physical: 1.0\n',
    )
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        ["validate", "--case", str(case_path),
         "--solver", str(valid / "solver.yml"),
         "--monitor", str(valid / "monitor.yml")]
    )

    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_constant_curvilinear_periodic_with_flow_direction_passes(tmp_path):
    """!
    @brief Test that curvilinear Constant IC passes when periodic and flow_direction is given.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_curv_periodic_fd.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace(
        '    mode: generated\n    generator: constant\n    params:\n      u_physical: 0.0\n      v_physical: 0.0\n      w_physical: 1.0\n',
        '    mode: generated\n    generator: streamwise_constant\n    params:\n      velocity_physical: 1.0\n      flow_direction: "+Zeta"\n',
    )
    case_text = case_text.replace(
        "  - face: \"-Zeta\"\n    type: INLET\n    handler: prescribed_velocity\n    source: {components: normal, expression: 1.0}\n",
        "  - face: \"-Zeta\"\n    type: PERIODIC\n    handler: geometric\n",
    )
    case_text = case_text.replace(
        "  - face: \"+Zeta\"\n    type: OUTLET\n    handler: conservation\n",
        "  - face: \"+Zeta\"\n    type: PERIODIC\n    handler: geometric\n",
    )
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        ["validate", "--case", str(case_path),
         "--solver", str(valid / "solver.yml"),
         "--monitor", str(valid / "monitor.yml")]
    )

    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_poiseuille_with_flow_direction_no_inlet_passes(tmp_path):
    """!
    @brief Test that Poiseuille with explicit flow_direction passes when fully periodic.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_pois_periodic.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace(
        '    mode: generated\n    generator: constant\n    params:\n      u_physical: 0.0\n      v_physical: 0.0\n      w_physical: 1.0\n',
        '    mode: generated\n    generator: poiseuille\n    params:\n      peak_velocity_physical: 1.0\n      flow_direction: "+Zeta"\n',
    )
    case_text = case_text.replace(
        "  - face: \"-Zeta\"\n    type: INLET\n    handler: prescribed_velocity\n    source: {components: normal, expression: 1.0}\n",
        "  - face: \"-Zeta\"\n    type: PERIODIC\n    handler: geometric\n",
    )
    case_text = case_text.replace(
        "  - face: \"+Zeta\"\n    type: OUTLET\n    handler: conservation\n",
        "  - face: \"+Zeta\"\n    type: PERIODIC\n    handler: geometric\n",
    )
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        ["validate", "--case", str(case_path),
         "--solver", str(valid / "solver.yml"),
         "--monitor", str(valid / "monitor.yml")]
    )

    assert result.returncode == 0
    assert "[SUCCESS] Validation completed" in result.stdout


def test_validate_analytical_tgv3d_accepts_file_grid(tmp_path):
    """!
    @brief Test that analytical TGV3D accepts a file-backed grid (field evaluated on that grid).
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_file_grid.yml"
    solver_path = tmp_path / "solver_analytical.yml"

    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case_cfg["grid"] = {
        "mode": "file",
        "source_file": str(valid / "case.yml"),
    }
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    solver_cfg = yaml.safe_load((valid / "solver.yml").read_text(encoding="utf-8"))
    solver_cfg["operation_mode"]["eulerian_field_source"] = "analytical"
    solver_path.write_text(yaml.safe_dump(solver_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(solver_path),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert "requires grid.mode" not in result.stderr


def test_validate_analytical_mode_accepts_grid_gen(tmp_path):
    """!
    @brief Test that an analytical field accepts a generated grid, as it does a file grid.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_grid_gen.yml"
    solver_path = tmp_path / "solver_analytical.yml"

    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {"config_file": str(valid / "case.yml"), "grid_type": "box"},
    }
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    solver_cfg = yaml.safe_load((valid / "solver.yml").read_text(encoding="utf-8"))
    solver_cfg["operation_mode"]["eulerian_field_source"] = "analytical"
    solver_path.write_text(yaml.safe_dump(solver_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(solver_path),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert "analytical field" not in result.stderr, result.stderr
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize(
    ("mutate", "expected"),
    [
        (lambda settings: settings.pop("im"), "must include"),
        (lambda settings: settings.__setitem__("im", [8]), "positive scalar integer"),
    ],
)
def test_validate_programmatic_ic_gen_requires_materializable_scalar_grid(tmp_path, mutate, expected):
    """!
    @brief Test that programmatic_c + ic_gen validates scalar settings needed for grid.run.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] mutate Mutation applied to programmatic_settings.
    @param[in] expected Expected validation error fragment.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    config = tmp_path / "ic.cfg"
    config.write_text("custom script input\n", encoding="utf-8")
    script = write_sized_ic_generator(config.parent / "custom_ic.py")
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {"field": "Ucat", "config_file": str(config), "script": str(script)}}}
    mutate(case_cfg["grid"]["programmatic_settings"])
    case_path = tmp_path / "case_programmatic_ic_gen_invalid.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 1
    assert "programmatic_c" in result.stderr
    assert "ic_gen" in result.stderr
    assert expected in result.stderr


def test_validate_particle_restart_mode_omission_warns_on_restart(tmp_path):
    """!
    @brief Test that validate particle restart mode omission warns on restart.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_path = tmp_path / "case_restart_warn.yml"
    case_text = (valid / "case.yml").read_text(encoding="utf-8")
    case_text = case_text.replace("  start_step: 0\n", "  start_step: 5\n")
    case_text = case_text.replace("    particles: {}\n", "    particles: {particles_per_cell: 1}\n")
    case_path.write_text(case_text, encoding="utf-8")

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 0
    assert "default to 'load'" in result.stderr


def test_validate_invalid_case_reports_structured_error():
    """!
    @brief Test that validate invalid case reports structured error.
    """
    valid = FIXTURES / "valid"
    invalid = FIXTURES / "invalid"
    result = run_picurv(
        [
            "validate",
            "--case",
            str(invalid / "case_missing_properties.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )
    assert result.returncode == 1
    assert "ERROR CFG_MISSING_SECTION" in result.stderr
    assert "key=properties" in result.stderr


def test_validate_invalid_cluster_and_study_fail():
    """!
    @brief Test that validate invalid cluster and study fail.
    """
    invalid = FIXTURES / "invalid"
    cluster_result = run_picurv(["validate", "--cluster", str(invalid / "cluster_bad_scheduler.yml")])
    assert cluster_result.returncode == 1
    assert "ERROR CFG_INVALID_VALUE" in cluster_result.stderr

    study_result = run_picurv(["validate", "--study", str(invalid / "study_bad_parameter_key.yml")])
    assert study_result.returncode == 1
    assert "ERROR CFG_INVALID_VALUE" in study_result.stderr


def test_dry_run_does_not_create_run_directories():
    """!
    @brief Test that dry run does not create run directories.
    """
    valid = FIXTURES / "valid"
    runs_dir = REPO_ROOT / "runs"
    before = {p.name for p in runs_dir.iterdir()} if runs_dir.exists() else set()

    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--dry-run",
        ]
    )
    after = {p.name for p in runs_dir.iterdir()} if runs_dir.exists() else set()

    assert result.returncode == 0
    assert "DRY-RUN PLAN" in result.stdout
    assert before == after


def test_dry_run_json_output_schema():
    """!
    @brief Test that dry run json output schema.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--dry-run",
            "--format",
            "json",
        ]
    )
    assert result.returncode == 0
    payload = json.loads(result.stdout)
    assert payload["mode"] == "dry-run"
    assert payload["launch_mode"] == "local"
    assert "solve" in payload["stages"]
    assert "post-process" in payload["stages"]
    assert payload["solver_num_procs_effective"] == 1
    assert payload["post_num_procs_effective"] == 1
    assert payload["stages"]["solve"]["num_procs_effective"] == 1
    assert payload["stages"]["post-process"]["num_procs_effective"] == 1


def test_dry_run_grid_gen_lists_planned_grid_artifacts(tmp_path):
    """!
    @brief Test that grid_gen dry-run previews generated and staged grid artifacts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    (tmp_path / "grid.cfg").write_text("[box]\nncells_i = 2\n", encoding="utf-8")
    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {
            "config_file": "grid.cfg",
            "grid_type": "box",
        },
    }
    case_path = tmp_path / "case_grid_gen.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    run_dir = Path(payload["run_dir_preview"])
    artifacts = {Path(path) for path in payload["artifacts"]}

    assert run_dir / "inputs" / "grid" / "grid.run" in artifacts
    assert run_dir / "inputs" / "grid" / "grid.generated.picgrid" in artifacts
    # The case asks for neither of these. PICurv produces inspection material for every
    # generated grid, so the plan lists them without being told to.
    assert run_dir / "output" / "analysis" / "metrics" / "grid.info" in artifacts
    assert run_dir / "output" / "visualization" / "precompute" / "grid.vts" in artifacts
    assert not run_dir.exists()


def test_dry_run_programmatic_ic_gen_lists_materialized_grid_artifact(tmp_path):
    """!
    @brief Test that programmatic_c + ic_gen dry-run previews the materialized grid.run bridge.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    config = tmp_path / "ic.cfg"
    config.write_text("custom script input\n", encoding="utf-8")
    script = write_sized_ic_generator(config.parent / "custom_ic.py")
    case_cfg["properties"]["initial_conditions"] = {"source": {"generator": "ic_gen", "params": {"field": "Ucat", "config_file": str(config), "script": str(script)}}}
    case_path = tmp_path / "case_programmatic_ic_gen.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 1
    payload = json.loads(result.stdout)
    assert any("generated only inside the simulator" in item for item in payload["blocking"])
    assert not Path(payload["run_dir_preview"]).exists()


def test_grid_gen_hyphenated_generator_keys_warn_without_aliasing(tmp_path):
    """!
    @brief Test that unsupported hyphenated grid.generator keys warn but remain ignored.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {
            "config_file": str(REPO_ROOT / "config" / "grids" / "coarse_square_tube_curved.cfg"),
            "grid-type": "sweep",
            "grid_type": "sweep",
            "cli_args": ["--ncells-i", "2", "--ncells-j", "2", "--ncells-k", "4", "--no-show-stats", "--no-write-vtk"],
        },
    }
    case_path = tmp_path / "case_grid_gen_hyphen.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    warning = "grid.generator.grid-type is ignored; use grid.generator.grid_type."

    validate_result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ],
        cwd=tmp_path,
    )
    assert validate_result.returncode == 0, validate_result.stderr
    assert warning in validate_result.stderr

    dry_run_result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )
    assert dry_run_result.returncode == 0, dry_run_result.stderr
    assert warning in dry_run_result.stderr

    run_result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--no-submit",
        ],
        cwd=tmp_path,
    )
    assert run_result.returncode == 0, run_result.stderr
    assert warning in run_result.stderr
    run_dirs = sorted((tmp_path / "runs").glob("case_grid_gen_hyphen_*"))
    assert len(run_dirs) == 1
    assert not (run_dirs[0] / "config" / "grid.generated.info").exists()


def test_dry_run_sliced_profile_lists_planned_artifacts(tmp_path):
    """!
    @brief Test dry-run previews sliced profile artifacts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    field_file, grid_file = tmp_path / "ufield.dat", tmp_path / "grid.picgrid"
    field_file.write_bytes(b"")
    write_canonical_picgrid(grid_file)
    case_cfg["grid"] = {"mode": "file", "source_file": str(grid_file)}
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {
                "type": "field_slice",
                "field_file": str(field_file),
                "grid_file": str(grid_file),
                "velocity_scale": 1.0,
                "slice": {"face": "+Zeta"},
            },
    }
    case_path = tmp_path / "case_generated_profile.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    run_dir = Path(payload["run_dir_preview"])
    artifacts = {Path(path) for path in payload["artifacts"]}

    profile_dir = run_dir / "inputs" / "inlet_profiles"
    assert profile_dir / "inlet_profile_block0_negZeta.sliced.dimensional.picslice" in artifacts
    assert profile_dir / "inlet_profile_block0_negZeta.picslice" in artifacts
    assert profile_dir / "profile.info" in artifacts
    assert not run_dir.exists()


def test_local_no_submit_solve_stages_grid_gen_without_executing(tmp_path):
    """!
    @brief Test that local --no-submit stages grid_gen solver artifacts without launching.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {
            "config_file": str(REPO_ROOT / "config" / "grids" / "coarse_square_tube_curved.cfg"),
            "grid_type": "sweep",
            "cli_args": ["--ncells-i", "2", "--ncells-j", "2", "--ncells-k", "4", "--no-show-stats", "--no-write-vtk"],
        },
    }
    case_path = tmp_path / "case_grid_gen.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--no-submit",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    run_dirs = sorted((tmp_path / "runs").glob("case_grid_gen_*"))
    assert len(run_dirs) == 1
    run_dir = run_dirs[0]
    assert (run_dir / "inputs" / "grid" / "grid.generated.picgrid").is_file()
    assert (run_dir / "inputs" / "grid" / "grid.run").is_file()
    assert next((run_dir / "config").glob("*.control")).is_file()
    assert not list((run_dir / "scheduler").glob("*solver.log"))

    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    solve_meta = submission["stages"]["solve"]
    assert submission["launch_mode"] == "local"
    assert submission["no_submit"] is True
    assert solve_meta["submitted"] is False
    assert "command" in solve_meta
    assert solve_meta["log_file"].endswith("_solver.log")


def test_precompute_generates_field_slice_profile_artifacts_from_case(tmp_path):
    """!
    @brief Test precompute materializes field_slice inlet profiles.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    workspace = make_workspace(tmp_path)
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    write_canonical_picgrid(workspace / "inputs" / "grids" / "grid.picgrid", dims=(9, 9, 9))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(10):
        for _j in range(10):
            for _i in range(10):
                values.extend([0.0, 0.0, 2.0])
    write_petsc_vec_binary(
        workspace / "inputs" / "reference_fields" / "ufield00010_0.dat", values
    )
    old_case = workspace / "config" / "inlet_profiles" / "old_case.yml"
    old_case.write_text(
        yaml.safe_dump({"properties": {"scaling": {"velocity_ref": 2.0}}}, sort_keys=False),
        encoding="utf-8",
    )
    case_cfg["grid"] = {"mode": "file", "source_file": "inputs/grids/grid.picgrid"}
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {
                "type": "field_slice",
                "field_file": "inputs/reference_fields/ufield00010_0.dat",
                "grid_file": "inputs/grids/grid.picgrid",
                "source_case": "config/inlet_profiles/old_case.yml",
                "slice": {"face": "+Zeta", "orientation": "opposite"},
            },
    }
    case_path = workspace / "config" / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        ["precompute", "--case", str(case_path), "--only", "inlet-profiles"],
        cwd=workspace,
    )

    assert result.returncode == 0, result.stderr
    payload = published_asset_payload(workspace, "inlet-profiles")
    profile = (
        payload / "inputs" / "inlet_profiles"
        / "inlet_profile_block0_negZeta.sliced.dimensional.picslice"
    )
    assert profile.is_file()
    summary = read_profile_info(payload)["profile_0"]
    assert summary["generator"] == "field_slice"
    assert float(summary["normal_dot"]) == pytest.approx(-1.0)
    assert float(summary["velocity_scale"]) == pytest.approx(2.0)


def test_local_no_submit_materializes_field_slice_profile(tmp_path):
    """!
    @brief Test run --solve --no-submit materializes field_slice profiles automatically.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    grid = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(9, 9, 9))
    values = []
    # Cell-centered Ucat occupies a DMDA sized (IM+1, JM+1, KM+1).
    for _k in range(10):
        for _j in range(10):
            for _i in range(10):
                values.extend([0.0, 0.0, 1.5])
    field = write_petsc_vec_binary(tmp_path / "ufield00010_0.dat", values)
    case_cfg["grid"] = {"mode": "file", "source_file": str(grid)}
    case_cfg["boundary_conditions"][4] = {
        "face": "-Zeta",
        "type": "INLET",
        "handler": "prescribed_velocity",
        "source": {
                "type": "field_slice",
                "field_file": str(field),
                "grid_file": str(grid),
                "velocity_scale": 1.0,
                "slice": {"face": "+Zeta", "orientation": "opposite"},
            },
    }
    case_path = tmp_path / "case_field_slice.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--no-submit",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    run_dirs = sorted((tmp_path / "runs").glob("case_field_slice_*"))
    assert len(run_dirs) == 1
    profile_dir = run_dirs[0] / "inputs" / "inlet_profiles"
    assert (profile_dir / "inlet_profile_block0_negZeta.sliced.dimensional.picslice").is_file()
    assert (profile_dir / "inlet_profile_block0_negZeta.picslice").is_file()


def test_local_no_submit_solve_post_stages_post_with_deferred_sources(tmp_path):
    """!
    @brief Test that local solve+post --no-submit stages post and defers source scanning.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--no-submit",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    run_dirs = sorted((tmp_path / "runs").glob("case_*"))
    assert len(run_dirs) == 1
    run_dir = run_dirs[0]
    recipe_dirs = list((run_dir / "config" / "post-recipes").iterdir())
    assert len(recipe_dirs) == 1
    assert (recipe_dirs[0] / "post.run").is_file()
    assert (recipe_dirs[0] / "post.yml").read_text(encoding="utf-8") == (valid / "post.yml").read_text(encoding="utf-8")
    assert (run_dir / "scheduler" / "post_lock_wrapper.py").is_file()

    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["launch_mode"] == "local"
    assert submission["stages"]["solve"]["submitted"] is False
    post_meta = submission["stages"]["post-process"]
    assert post_meta["submitted"] is False
    assert post_meta["source_frontier_deferred"] is True
    assert "command" in post_meta


def _dry_run_post_stage(tmp_path, run_dir, post_cfg, *extra):
    """!
    @brief Dry-run a post-only invocation and return its post-process stage plan.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] run_dir Run directory to post-process.
    @param[in] post_cfg Post recipe to write and pass.
    @param[in] extra Additional CLI arguments.
    @return The `post-process` stage of the JSON plan.
    """
    post_path = tmp_path / f"post_{run_dir.name}.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")
    result = run_picurv(
        ["run", "--post-process", "--run-dir", str(run_dir), "--post", str(post_path),
         *extra, "--dry-run", "--format", "json"],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)["stages"]["post-process"]


def test_dry_run_post_process_keeps_existing_output_and_plans_the_rest(tmp_path):
    """!
    @brief Test that a plain post run keeps valid output and plans only the missing steps.

    Output written before step records existed is adopted when it is newer than its
    checkpoint, so upgrading does not recompute a finished window.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="keeps_output")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 7))

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["steps_to_process"] == [7, 8, 9, 10]
    assert stage["steps_current"] == 7
    assert stage["process_reasons"] == {"missing": 4}
    assert stage["effective_start_step"] == 7
    assert stage["effective_end_step"] == 10
    assert stage["launch_command"][1].endswith("post_lock_wrapper.py")
    assert "--post-recipe" in stage["launch_command"]
    assert any(str(REPO_ROOT / "bin" / "postprocessor") == token for token in stage["launch_command"])

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg, "--recompute")
    assert stage["steps_to_process"] == list(range(0, 11))
    assert "--recompute" in stage["launch_command"]


def test_dry_run_post_process_processes_only_the_missing_steps(tmp_path):
    """!
    @brief Test that steps missing in the middle of a window are processed alone.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="gaps")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    create_post_outputs(run_dir, post_cfg, monitor_cfg,
                        euler_steps=[step for step in range(0, 11) if step not in (0, 3, 7)])

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["steps_to_process"] == [0, 3, 7]
    assert stage["steps_current"] == 8


def test_dry_run_post_process_skips_complete_window(tmp_path):
    """!
    @brief Test that a post run skips launch when every requested step is up to date.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="resume_complete")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 11))

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["skip_reason"] == "already-complete-window"
    assert stage["post_skipped_as_complete"] is True
    assert stage["launch_command"] == []


def test_dry_run_post_process_reprocesses_output_older_than_its_checkpoint(tmp_path):
    """!
    @brief Test that unrecorded output older than its checkpoint is treated as stale.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="stale")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 11))
    marker = run_dir / "output" / "checkpoints" / f"step_{4:012d}" / "COMMITTED"
    later = max(path.stat().st_mtime for path in run_dir.rglob("*.vts")) + 60
    os.utime(marker, (later, later))

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["steps_to_process"] == [4]
    assert stage["process_reasons"] == {"checkpoint": 1}


def test_post_requires_only_the_archived_checkpoints_it_reads(tmp_path):
    """!
    @brief Test that an offloaded run blocks post only for checkpoints it must process.

    A step whose output is up to date is not read, so its archived checkpoint does not
    block a run that finds the window complete; a step still to be processed does, with
    the restore command for that step.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="offloaded")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_path = tmp_path / "post_offloaded.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    (run_dir / ".picurv-storage.json").write_text(
        json.dumps({"storage_schema_version": 1, "archive_id": "a" * 32, "local_pruned": True}),
        encoding="utf-8",
    )
    command = ["run", "--post-process", "--run-dir", str(run_dir), "--post", str(post_path)]

    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 10))
    result = run_picurv(command, cwd=tmp_path)
    assert result.returncode != 0
    assert "--checkpoint 10" in result.stderr and "--checkpoint 9" not in result.stderr

    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 11))
    result = run_picurv(command, cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "Every requested step is up to date" in result.stdout


def test_recompute_requires_post_process(tmp_path):
    """!
    @brief Test that --recompute is refused without a post stage to apply to.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(["run", "--recompute", "--solve", "--case", str(valid / "case.yml"),
                         "--solver", str(valid / "solver.yml"), "--monitor", str(valid / "monitor.yml")],
                        cwd=tmp_path)
    assert result.returncode != 0
    assert "requires --post-process" in result.stderr


def test_dry_run_post_process_changed_step_interval_is_a_new_recipe(tmp_path):
    """!
    @brief Test that a changed step_interval is its own recipe and plans its whole cadence.

    The cadence is part of the recipe identity, so each cadence keeps its own output
    directory; the earlier cadence's files are neither reused nor overwritten.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="interval_change")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    create_post_source_steps(run_dir, monitor_cfg, range(0, 11))
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 7))
    post_cfg["run_control"]["step_interval"] = 2

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["steps_current"] == 0
    assert stage["steps_to_process"] == [0, 2, 4, 6, 8, 10]


def test_dry_run_post_process_caps_to_current_live_source_frontier(tmp_path):
    """!
    @brief Test that post dry-run plans only the steps whose checkpoints are committed.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="live_prefix")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_path = tmp_path / "post_live_prefix.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")

    create_post_source_steps(run_dir, monitor_cfg, range(0, 5))

    result = run_picurv(
        [
            "run",
            "--post-process",
            "--run-dir",
            str(run_dir),
            "--post",
            str(post_path),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    stage = json.loads(result.stdout)["stages"]["post-process"]
    assert stage["source_frontier_step"] == 4
    assert stage["effective_start_step"] == 0
    assert stage["effective_end_step"] == 4
    assert stage["skip_reason"] is None


def test_paraview_series_is_presentation_only_for_recipe_identity():
    """! @brief Verify PVD indexing reuses compatible VTK output recipe identity."""
    picurv = load_picurv_module()
    base = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    enabled = json.loads(json.dumps(base))
    enabled["io"]["paraview_series"] = {"enabled": True, "scope": "lineage"}

    assert picurv.compute_post_recipe_id(base) == picurv.compute_post_recipe_id(enabled)


def test_paraview_series_uses_checkpoint_physical_time_and_refreshes_live_output(tmp_path):
    """!
    @brief Verify live collection refresh uses checkpoint time instead of step times dt.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["run_control"].update({"start_step": 0, "total_steps": 20, "dt_physical": 99.0})
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="live_pvd", case_cfg=case_cfg)
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"].update({"start_step": 0, "end_step": 20, "step_interval": 10})
    post_cfg["io"]["paraview_series"] = {"enabled": True, "scope": "lineage"}
    (run_dir / "manifest.json").write_text(json.dumps({
        "run_id": run_dir.name, "lineage": {"relationship": "root"}
    }), encoding="utf-8")
    create_post_source_steps(run_dir, monitor_cfg, [0, 10])
    set_checkpoint_time(run_dir, 0, 2.5)
    set_checkpoint_time(run_dir, 10, 3.0)
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=[0, 10])

    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(run_dir))
    [pvd] = picurv.finalize_post_paraview_series(str(run_dir), runtime)
    datasets = ElementTree.parse(pvd).getroot().findall(".//DataSet")
    assert [float(node.get("timestep")) for node in datasets] == [2.5, 3.0]

    create_post_source_steps(run_dir, monitor_cfg, [20])
    set_checkpoint_time(run_dir, 20, 4.25)
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=[20])
    picurv.finalize_post_paraview_series(str(run_dir), runtime)
    datasets = ElementTree.parse(pvd).getroot().findall(".//DataSet")
    assert [float(node.get("timestep")) for node in datasets] == [2.5, 3.0, 4.25]


def test_paraview_series_reports_physical_time_when_dimensionalized(tmp_path):
    """!
    @brief A dimensionalized collection times frames in seconds: solver time times L/U.
    @details Checkpoints record solver time. With L = 2 m and U = 4 m/s the reference time
             is 0.5 s, so checkpoint times 2 and 6 become 1 and 3; without
             dimensionalization the collection stays in solver time, like its frames.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["properties"]["scaling"] = {"length_ref": 2.0, "velocity_ref": 4.0}
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="scaled_pvd", case_cfg=case_cfg)
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"].update({"start_step": 0, "end_step": 10, "step_interval": 10})
    post_cfg["io"]["paraview_series"] = {"enabled": True, "scope": "run"}
    (run_dir / "manifest.json").write_text(json.dumps({
        "run_id": run_dir.name, "lineage": {"relationship": "root"}
    }), encoding="utf-8")
    create_post_source_steps(run_dir, monitor_cfg, [0, 10])
    set_checkpoint_time(run_dir, 0, 2.0)
    set_checkpoint_time(run_dir, 10, 6.0)
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=[0, 10])

    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(run_dir))
    [pvd] = picurv.finalize_post_paraview_series(str(run_dir), runtime)
    datasets = ElementTree.parse(pvd).getroot().findall(".//DataSet")
    assert [float(node.get("timestep")) for node in datasets] == pytest.approx([1.0, 3.0])

    post_cfg["global_operations"]["dimensionalize"] = False
    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(run_dir))
    create_post_outputs(run_dir, runtime, monitor_cfg, euler_steps=[0, 10])
    [pvd] = picurv.finalize_post_paraview_series(str(run_dir), runtime)
    datasets = ElementTree.parse(pvd).getroot().findall(".//DataSet")
    assert [float(node.get("timestep")) for node in datasets] == pytest.approx([2.0, 6.0])


def test_paraview_lineage_flattens_nested_branches_and_child_wins_fork(tmp_path):
    """!
    @brief Verify nested lineage clips parents at forks across changed dt and cadence.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"].update({"start_step": 0, "end_step": 40, "step_interval": 5})
    post_cfg["io"]["paraview_series"] = {"enabled": True, "scope": "lineage"}
    runs = []
    for name in ("A", "B", "C"):
        run, _case, monitor = create_post_run_dir(tmp_path, name=name)
        runs.append((run, monitor))
    a, monitor = runs[0]
    b, _ = runs[1]
    c, _ = runs[2]
    (a / "manifest.json").write_text(json.dumps({
        "run_id": "A", "lineage": {"relationship": "root"}
    }), encoding="utf-8")
    (b / "manifest.json").write_text(json.dumps({
        "run_id": "B", "lineage": {"relationship": "branch", "parent_run_id": "A",
                                       "parent_path": str(a), "checkpoint_step": 10,
                                       "statistics_state": "carry"}
    }), encoding="utf-8")
    (c / "manifest.json").write_text(json.dumps({
        "run_id": "C", "lineage": {"relationship": "branch", "parent_run_id": "B",
                                       "parent_path": str(b), "checkpoint_step": 25,
                                       "statistics_state": "carry"}
    }), encoding="utf-8")
    frames = {
        a: [(0, 0.0), (5, 0.5), (10, 1.0)],
        b: [(10, 1.0), (15, 1.2), (20, 1.4), (25, 1.6)],
        c: [(25, 1.6), (30, 2.1), (40, 3.1)],
    }
    for run, values in frames.items():
        create_post_source_steps(run, monitor, [step for step, _time in values])
        create_post_outputs(run, post_cfg, monitor, euler_steps=[step for step, _time in values])
        for step, physical_time in values:
            set_checkpoint_time(run, step, physical_time)

    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(c))
    [pvd] = picurv.finalize_post_paraview_series(str(c), runtime)
    datasets = ElementTree.parse(pvd).getroot().findall(".//DataSet")
    files = [node.get("file") for node in datasets]
    assert [float(node.get("timestep")) for node in datasets] == [0.0, 0.5, 1.0, 1.2, 1.4, 1.6, 2.1, 3.1]
    assert sum(name.endswith("eulerian_data_00010.vts") for name in files) == 1
    assert "B" in next(name for name in files if name.endswith("eulerian_data_00010.vts"))
    assert next(name for name in files if name.endswith("eulerian_data_00025.vts")) == "eulerian_data_00025.vts"


def test_paraview_particle_series_starts_at_branch_when_particles_reinitialize(tmp_path):
    """!
    @brief Verify a reinitialized particle collection begins at its branch.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"].update({"start_step": 0, "end_step": 20, "step_interval": 10})
    post_cfg["io"].update({
        "output_particles": True, "particle_fields": ["position"],
        "paraview_series": {"enabled": True, "scope": "lineage"},
    })
    parent, parent_case, monitor = create_post_run_dir(tmp_path, name="particle_parent")
    child_case = json.loads(json.dumps(parent_case))
    child_case.setdefault("models", {}).setdefault("physics", {}).setdefault("particles", {})["restart_mode"] = "init"
    child, _, _ = create_post_run_dir(tmp_path, name="particle_child", case_cfg=child_case, monitor_cfg=monitor)
    (parent / "manifest.json").write_text(json.dumps({"run_id": "particle_parent", "lineage": {"relationship": "root"}}), encoding="utf-8")
    (child / "manifest.json").write_text(json.dumps({
        "run_id": "particle_child", "lineage": {"relationship": "branch", "parent_run_id": "particle_parent",
        "parent_path": str(parent), "checkpoint_step": 10, "statistics_state": "reset"}
    }), encoding="utf-8")
    for run, values in ((parent, [(0, 0.0)]), (child, [(10, 1.0), (20, 2.0)])):
        create_post_source_steps(run, monitor, [step for step, _time in values], include_particles=True)
        create_post_outputs(run, post_cfg, monitor,
                            euler_steps=[step for step, _time in values],
                            particle_steps=[step for step, _time in values])
        for step, physical_time in values:
            set_checkpoint_time(run, step, physical_time)

    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(child))
    paths = picurv.finalize_post_paraview_series(str(child), runtime)
    particle_pvd = next(path for path in paths if path.endswith("Particle.pvd"))
    particle_files = [node.get("file") for node in ElementTree.parse(particle_pvd).getroot().findall(".//DataSet")]
    assert len(particle_files) == 2
    assert all("particle_child" not in name or name.endswith(("00010.vtp", "00020.vtp")) for name in particle_files)
    assert not any("particle_parent" in name for name in particle_files)


def test_a_moved_run_is_pointed_at_its_new_location(tmp_path):
    """!
    @brief Test that opening a moved run rewrites its generated paths once.

    The old root comes from the manifest, or, for a run staged before the manifest
    recorded it, from a control-file path that names one of the run's own files. An
    unmoved run is left untouched.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    old = tmp_path / "old" / "run1"
    (old / "config").mkdir(parents=True)
    (old / "inputs" / "grid").mkdir(parents=True)
    (old / "inputs" / "grid" / "grid.run").write_text("grid")
    control = old / "config" / "run1.control"
    control.write_text(f"-grid_file {old}/inputs/grid/grid.run\n-other /data/inputs/x.dat\n")
    (old / "config" / "case.yml").write_text("models: {}\nboundary_conditions: []\n")
    (old / "config" / "monitor.yml").write_text("io: {}\nlogging: {}\n")
    (old / "manifest.json").write_text(json.dumps({"run_id": "run1", "root_path": str(old)}))
    assert picurv.adopt_relocated_artifact(str(old)) == 0

    new = tmp_path / "new" / "renamed"
    new.parent.mkdir()
    old.rename(new)
    assert picurv.adopt_relocated_artifact(str(new), dry_run=True) == 0
    assert str(old) in (new / "config" / "run1.control").read_text()
    assert picurv.adopt_relocated_artifact(str(new)) >= 1
    text = (new / "config" / "run1.control").read_text()
    assert f"{new}/inputs/grid/grid.run" in text and "/data/inputs/x.dat" in text
    assert json.loads((new / "manifest.json").read_text())["root_path"] == str(new)
    assert picurv.adopt_relocated_artifact(str(new)) == 0

    legacy = tmp_path / "legacy"
    new.rename(legacy)
    manifest = json.loads((legacy / "manifest.json").read_text())
    manifest.pop("root_path")
    (legacy / "manifest.json").write_text(json.dumps(manifest))
    assert picurv.adopt_relocated_artifact(str(legacy)) >= 1
    assert f"{legacy}/inputs/grid/grid.run" in (legacy / "config" / "run1.control").read_text()


def test_a_moved_study_is_pointed_at_its_new_location(tmp_path):
    """!
    @brief Test that a moved study's case index and scripts are rewritten to its new root.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    old = tmp_path / "studies" / "s1"
    (old / "scheduler").mkdir(parents=True)
    (old / "study_manifest.json").write_text(json.dumps({"study_id": "s1", "paths": {"study_dir": str(old)}}))
    (old / "scheduler" / "case_index.tsv").write_text(f"0\tcase_0000\t{old}/cases/case_0000\n")
    new = tmp_path / "elsewhere" / "s1"
    new.parent.mkdir()
    old.rename(new)
    assert picurv.adopt_relocated_artifact(str(new), kind="study") == 2
    assert f"{new}/cases/case_0000" in (new / "scheduler" / "case_index.tsv").read_text()
    manifest = json.loads((new / "study_manifest.json").read_text())
    assert manifest["paths"]["study_dir"] == str(new)


def test_lineage_enabled_post_plan_starts_at_child_owned_cadence(tmp_path):
    """!
    @brief Verify a full logical post window intersects the branch's local ownership.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir, case_cfg, monitor_cfg = create_post_run_dir(tmp_path, name="branch_plan")
    case_cfg["run_control"].update({"start_step": 12, "total_steps": 20})
    (run_dir / "config" / "case.yml").write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")
    (run_dir / "manifest.json").write_text(json.dumps({
        "run_id": "branch_plan", "lineage": {"relationship": "branch",
        "parent_run_id": "parent", "parent_path": str(tmp_path / "parent"),
        "checkpoint_step": 12}
    }), encoding="utf-8")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"].update({"start_step": 0, "end_step": 30, "step_interval": 5})
    post_cfg["io"]["paraview_series"] = {"enabled": True, "scope": "lineage"}
    create_post_source_steps(run_dir, monitor_cfg, [15, 20, 25, 30])

    plan = picurv.build_post_execution_plan(
        str(run_dir), "branch_plan", case_cfg, monitor_cfg, post_cfg,
        allow_source_frontier_scan=True,
    )
    assert plan["requested_start_step"] == 0
    assert plan["owned_start_step"] == 15
    assert plan["effective_start_step"] == 15
    assert plan["effective_end_step"] == 30


def test_dry_run_post_process_reports_nothing_available_yet_when_start_is_beyond_frontier(tmp_path):
    """!
    @brief Test that post dry-run no-ops when the requested window begins beyond the current source frontier.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="live_none")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"]["start_step"] = 5
    post_cfg["run_control"]["end_step"] = 10
    post_path = tmp_path / "post_live_none.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")

    create_post_source_steps(run_dir, monitor_cfg, range(0, 5))

    result = run_picurv(
        [
            "run",
            "--post-process",
            "--run-dir",
            str(run_dir),
            "--post",
            str(post_path),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    stage = json.loads(result.stdout)["stages"]["post-process"]
    assert stage["skip_reason"] == "nothing-available-yet"
    assert stage["launch_command"] == []


def test_dry_run_post_process_reports_nearest_available_source_steps(tmp_path):
    """!
    @brief Test that post processes the committed steps and reports the nearest ones when the window's start is missing.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="live_gap_at_start")
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    post_cfg["run_control"]["start_step"] = 0
    post_cfg["run_control"]["end_step"] = 15000
    post_cfg["run_control"]["step_interval"] = 500
    post_path = tmp_path / "post_live_gap_at_start.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")

    create_post_source_steps(run_dir, monitor_cfg, range(1000, 15001, 500))

    result = run_picurv(
        [
            "run",
            "--post-process",
            "--run-dir",
            str(run_dir),
            "--post",
            str(post_path),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    stage = json.loads(result.stdout)["stages"]["post-process"]
    diagnostic = stage["source_frontier_diagnostic"]
    # Committed steps are processed even though the window's first steps are missing.
    assert stage["skip_reason"] is None
    assert stage["steps_to_process"] == list(range(1000, 15001, 500))
    assert stage["steps_unavailable"] == [0, 500]
    assert stage["source_frontier_step"] is None
    assert diagnostic["first_requested_step"] == 0
    assert diagnostic["first_incomplete_step"] == 0
    assert diagnostic["closest_complete_step_to_start"] == 1000
    assert diagnostic["closest_complete_step_to_end"] == 15000
    assert "checkpoints/step_000000000000/checkpoint.meta" in diagnostic["missing_files_for_first_incomplete_step"]


def test_dry_run_post_process_requires_all_requested_output_families(tmp_path):
    """!
    @brief Test that a step of a mixed Eulerian/particle/statistics recipe is up to date only when every requested artifact family has it.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="mixed_resume")
    post_cfg = {
        "run_control": {"start_step": 0, "end_step": 3, "step_interval": 1},
        "io": {
            "output_directory": "visualization/mixed",
            "output_filename_prefix": "field_data",
            "particle_filename_prefix": "particle_data",
            "eulerian_fields": ["Ucat_nodal"],
            "output_particles": True,
            "particle_fields": ["position"],
        },
        "statistics_pipeline": {"tasks": ["msd"], "output_prefix": "MixedStats"},
    }
    post_path = tmp_path / "post_mixed.yml"
    post_path.write_text(yaml.safe_dump(post_cfg, sort_keys=False), encoding="utf-8")

    create_post_source_steps(run_dir, monitor_cfg, range(0, 4), include_particles=True)
    create_post_outputs(run_dir, post_cfg, monitor_cfg, euler_steps=range(0, 3), particle_steps=range(0, 3), stats_steps=(0, 1))

    stage = _dry_run_post_stage(tmp_path, run_dir, post_cfg)
    assert stage["steps_current"] == 2
    assert stage["steps_to_process"] == [2, 3]


def test_post_process_run_dir_accepts_null_source_data_mapping(tmp_path):
    """!
    @brief Test that post process run dir accepts null source data mapping.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_post_process_run_dir_accepts_null_source_data_mapping()`.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()

    run_dir = tmp_path / "existing_run"
    config_dir = run_dir / "config"
    logs_dir = run_dir / "logs"
    config_dir.mkdir(parents=True)
    logs_dir.mkdir()


    shutil.copy2(valid / "case.yml", config_dir / "case.yml")
    shutil.copy2(valid / "monitor.yml", config_dir / "monitor.yml")
    (config_dir / "existing_run.control").write_text("# control placeholder\n", encoding="utf-8")
    create_post_source_steps(run_dir, picurv.read_yaml_file(str(valid / "monitor.yml")), range(0, 11))

    post_cfg = picurv.read_yaml_file(str(valid / "post.yml"))
    post_cfg["source_data"] = None
    post_cfg["io"]["output_directory"] = "viz/null_source_data"
    post_path = tmp_path / "post_null_source_data.yml"
    picurv.write_yaml_file(str(post_path), post_cfg)

    calls = []

    def fake_resolve_runtime_executable(name):
        """!
        @brief Return a stub runtime executable path for wrapper-stage tests.
        @param[in] name Argument passed to `fake_resolve_runtime_executable()`.
        @return Value returned by `fake_resolve_runtime_executable()`.
        """
        return f"/tmp/fake/{name}"

    def fake_execute_command(command, run_dir_arg, log_filename, monitor_cfg=None):
        """!
        @brief Record staged execute-command requests without launching a process.
        @param[in] command Argument passed to `fake_execute_command()`.
        @param[in] run_dir_arg Argument passed to `fake_execute_command()`.
        @param[in] log_filename Argument passed to `fake_execute_command()`.
        @param[in] monitor_cfg Argument passed to `fake_execute_command()`.
        """
        calls.append(
            {
                "command": command,
                "run_dir": run_dir_arg,
                "log_filename": log_filename,
            }
        )

    original_resolve = picurv.resolve_runtime_executable
    original_execute = picurv.execute_command
    original_index_bytes = picurv.runtime_petsc_index_bytes
    # The fake binaries carry no stamp; keep the width the fixture checkpoint was written at.
    picurv.runtime_petsc_index_bytes = lambda: petsc_index_bytes()
    picurv.resolve_runtime_executable = fake_resolve_runtime_executable
    picurv.execute_command = fake_execute_command

    try:
        args = SimpleNamespace(
            dry_run=False,
            cluster=None,
            scheduler=None,
            num_procs=1,
            solve=False,
            post_process=True,
            run_dir=str(run_dir),
            post=str(post_path),
            case=None,
            solver=None,
            monitor=None,
            no_submit=False,
        )
        picurv.run_workflow(args)
    finally:
        picurv.resolve_runtime_executable = original_resolve
        picurv.runtime_petsc_index_bytes = original_index_bytes
        picurv.execute_command = original_execute

    assert len(calls) == 1
    assert calls[0]["command"][1].endswith("post_lock_wrapper.py")
    assert any(token.endswith("/postprocessor") for token in calls[0]["command"])
    assert calls[0]["log_filename"] == os.path.join("scheduler", "existing_run_eulerian_data.log")
    recipe_dirs = list((config_dir / "post-recipes").iterdir())
    assert len(recipe_dirs) == 1
    assert (recipe_dirs[0] / "post.run").is_file()
    assert (recipe_dirs[0] / "post.yml").read_text(encoding="utf-8") == post_path.read_text(encoding="utf-8")
    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["stages_completed_or_submitted"] == ["post-process"]


POST_JOB_STAND_IN = (
    "import sys\n"
    "steps_file, prefix, calls, fail_at = sys.argv[1:5]\n"
    "steps = [int(line) for line in open(steps_file) if line.strip()]\n"
    "open(calls, 'a').write(','.join(map(str, steps)) + '\\n')\n"
    "if fail_at == 'skip':\n"
    "    sys.exit(0)\n"
    "for index, step in enumerate(steps):\n"
    "    if index == int(fail_at):\n"
    "        sys.exit(3)\n"
    "    open(f'{prefix}_{step:05d}.vts', 'w').write('vtk')\n"
)


def test_post_job_plans_at_launch_records_output_and_skips_valid_steps(tmp_path):
    """!
    @brief Test the lock wrapper's launch-time planning and output recording end to end.

    A stand-in postprocessor writes one file per listed step. The first job processes
    every step and records it; a second launches nothing; a deleted step is processed
    alone; a job that fails part-way keeps the steps it finished; a job that exits
    cleanly without its output is reported.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    run_dir, _, monitor_cfg = create_post_run_dir(tmp_path, name="post_job")
    create_post_source_steps(run_dir, monitor_cfg, range(0, 5))
    post_cfg = {"run_control": {"start_step": 0, "end_step": 4, "step_interval": 1},
                "io": {"output_directory": "viz", "output_filename_prefix": "Field",
                       "eulerian_fields": ["Ucat_nodal"]}}
    runtime, _ = picurv.apply_canonical_post_paths(post_cfg, str(run_dir))
    archived = Path(picurv.get_post_recipe_root(str(run_dir), runtime)) / "post.yml"
    archived.parent.mkdir(parents=True)
    picurv.write_yaml_file(str(archived), post_cfg)
    viz = Path(picurv._post_output_directory_abs(str(run_dir), runtime))
    viz.mkdir(parents=True)
    steps_file = picurv.get_post_step_list_path(str(run_dir), runtime)
    calls = tmp_path / "calls.txt"
    postprocessor = tmp_path / "postprocessor"
    postprocessor.write_text("build one")
    state_path = Path(picurv.get_post_resume_state_path(str(run_dir), runtime))

    def launch(fail_at=-1):
        """!
        @brief Run one post job through the wrapper with the stand-in postprocessor.
        @param[in] fail_at Index of the listed step at which the stand-in fails, or -1.
        @return Completed process.
        """
        command, _ = picurv.build_post_locked_command(
            str(run_dir), "fingerprint",
            [sys.executable, "-c", POST_JOB_STAND_IN, steps_file, str(viz / "Field"),
             str(calls), str(fail_at)],
            post_recipe=str(archived), postprocessor=str(postprocessor),
        )
        return subprocess.run(command, cwd=run_dir, text=True, capture_output=True)

    result = launch()
    assert result.returncode == 0, result.stderr
    assert calls.read_text().splitlines() == ["0,1,2,3,4"]
    records = json.loads(state_path.read_text())["steps"]
    assert sorted(records, key=int) == ["0", "1", "2", "3", "4"]
    assert records["2"]["postprocessor"] == picurv._file_sha256(str(postprocessor))
    assert not Path(steps_file).exists() and not Path(steps_file + ".json").exists()

    result = launch()
    assert result.returncode == 0, result.stderr
    assert "not launched" in result.stdout
    assert calls.read_text().splitlines() == ["0,1,2,3,4"]

    (viz / "Field_00002.vts").unlink()
    assert launch().returncode == 0
    assert calls.read_text().splitlines()[-1] == "2"

    (viz / "Field_00003.vts").unlink()
    (viz / "Field_00004.vts").unlink()
    result = launch(fail_at=1)
    assert result.returncode == 3
    assert calls.read_text().splitlines()[-1] == "3,4"
    assert "recorded 1 of 2" in result.stdout
    assert launch().returncode == 0
    assert calls.read_text().splitlines()[-1] == "4"
    assert "lack an output" not in result.stderr        # a failed job's gap is its failure

    # A postprocessor that ignores a key exits cleanly without writing the output it
    # names; that is the pinned-executable case, and it is reported.
    (viz / "Field_00001.vts").unlink()
    result = launch(fail_at="skip")
    assert result.returncode == 0
    assert "recorded 0 of 1" in result.stdout
    assert "exited cleanly, but 1 planned step(s) lack an output" in result.stderr


def test_post_lock_wrapper_refuses_second_writer(tmp_path):
    """!
    @brief Test that the post lock wrapper refuses a second concurrent writer for the same run directory.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir, _, _ = create_post_run_dir(tmp_path, name="post_lock_run")
    wrapper_path = Path(picurv.ensure_post_lock_wrapper(str(run_dir)))
    lock_paths = picurv.get_post_lock_paths(str(run_dir))
    hold_script = tmp_path / "hold_wrapper.py"
    hold_script.write_text("import time\ntime.sleep(2)\n", encoding="utf-8")

    first = subprocess.Popen(
        [
            str(wrapper_path),
            "--lock-file",
            lock_paths["lock_file"],
            "--metadata-file",
            lock_paths["metadata_file"],
            "--run-dir",
            str(run_dir),
            "--recipe-fingerprint",
            "fingerprint-a",
            "--",
            sys.executable,
            str(hold_script),
        ],
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    try:
        time.sleep(0.25)
        second = subprocess.run(
            [
                str(wrapper_path),
                "--lock-file",
                lock_paths["lock_file"],
                "--metadata-file",
                lock_paths["metadata_file"],
                "--run-dir",
                str(run_dir),
                "--recipe-fingerprint",
                "fingerprint-b",
                "--",
                sys.executable,
                "-c",
                "print('ok')",
            ],
            text=True,
            capture_output=True,
            timeout=30,
            check=False,
        )
        assert second.returncode == 2
        assert "Post stage already active" in second.stderr
    finally:
        stdout, stderr = first.communicate(timeout=10)
        assert first.returncode == 0, stdout + stderr


def test_local_solve_wrapper_log_is_routed_to_scheduler_dir(tmp_path):
    """!
    @brief Test that local solver wrapper output goes to scheduler/ for new runs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_local_solve_wrapper_log_is_routed_to_scheduler_dir()`.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    calls = []

    def fake_resolve_runtime_executable(name):
        """!
        @brief Return a fake runtime executable path.
        @param[in] name Argument passed to `fake_resolve_runtime_executable()`.
        @return Value returned by `fake_resolve_runtime_executable()`.
        """
        return f"/tmp/fake/{name}"

    def fake_execute_command(command, run_dir_arg, log_filename, monitor_cfg=None):
        """!
        @brief Capture execute_command inputs instead of launching.
        @param[in] command Argument passed to `fake_execute_command()`.
        @param[in] run_dir_arg Argument passed to `fake_execute_command()`.
        @param[in] log_filename Argument passed to `fake_execute_command()`.
        @param[in] monitor_cfg Argument passed to `fake_execute_command()`.
        """
        calls.append(
            {
                "command": command,
                "run_dir": run_dir_arg,
                "log_filename": log_filename,
            }
        )

    original_resolve = picurv.resolve_runtime_executable
    original_execute = picurv.execute_command
    original_cwd = os.getcwd()
    picurv.resolve_runtime_executable = fake_resolve_runtime_executable
    picurv.execute_command = fake_execute_command

    try:
        os.chdir(tmp_path)
        args = SimpleNamespace(
            dry_run=False,
            cluster=None,
            scheduler=None,
            num_procs=1,
            solve=True,
            post_process=False,
            run_dir=None,
            post=None,
            case=str(valid / "case.yml"),
            solver=str(valid / "solver.yml"),
            monitor=str(valid / "monitor.yml"),
            no_submit=False,
        )
        picurv.run_workflow(args)
    finally:
        os.chdir(original_cwd)
        picurv.resolve_runtime_executable = original_resolve
        picurv.execute_command = original_execute

    assert len(calls) == 1
    assert calls[0]["command"][0].endswith("/simulator")
    assert calls[0]["log_filename"].startswith("scheduler/")
    assert calls[0]["log_filename"].endswith("_solver.log")
    run_dir = Path(calls[0]["run_dir"])
    assert run_dir.parent == tmp_path / "runs"
    assert (run_dir / "scheduler").is_dir()


def test_execute_command_writes_scheduler_log_and_sets_log_level(tmp_path):
    """!
    @brief Test that execute_command launches a real subprocess and writes scheduler logs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    exe = write_executable(
        tmp_path / "fake_runtime.sh",
        "\n".join(
            [
                "#!/bin/sh",
                "printf 'PWD=%s\\n' \"$PWD\"",
                "printf 'LOG_LEVEL=%s\\n' \"${LOG_LEVEL:-}\"",
                "printf 'ARGS=%s\\n' \"$*\"",
                "mkdir -p results",
                "printf 'ready\\n'",
            ]
        )
        + "\n",
    )

    picurv.execute_command(
        [str(exe), "--flag", "value"],
        str(run_dir),
        os.path.join("scheduler", "stage.log"),
        {"logging": {"verbosity": "debug"}},
    )

    log_text = (run_dir / "scheduler" / "stage.log").read_text(encoding="utf-8")
    assert f"PWD={run_dir}" in log_text
    assert "LOG_LEVEL=DEBUG" in log_text
    assert "ARGS=--flag value" in log_text
    assert (run_dir / "results").is_dir()


def test_execute_command_basename_log_uses_logs_dir_and_inherits_env(tmp_path, monkeypatch):
    """!
    @brief Test that basename log filenames are routed to `logs/` with inherited env vars.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    exe = write_executable(
        tmp_path / "fake_inherit_runtime.sh",
        "\n".join(
            [
                "#!/bin/sh",
                "printf 'LOG_LEVEL=%s\\n' \"${LOG_LEVEL:-}\"",
            ]
        )
        + "\n",
    )
    monkeypatch.setenv("LOG_LEVEL", "TRACE")

    picurv.execute_command([str(exe)], str(run_dir), "plain.log", None)

    log_text = (run_dir / "logs" / "plain.log").read_text(encoding="utf-8")
    assert "LOG_LEVEL=TRACE" in log_text


def test_execute_command_missing_binary_exits_cleanly(tmp_path):
    """!
    @brief Test that execute_command exits cleanly when the binary cannot be found.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    run_dir.mkdir()

    with pytest.raises(SystemExit) as exc_info:
        picurv.execute_command(
            [str(tmp_path / "does-not-exist")],
            str(run_dir),
            os.path.join("scheduler", "missing.log"),
            {},
        )

    assert exc_info.value.code == 1


def test_summarize_latest_json_reads_existing_runtime_artifacts(tmp_path):
    """!
    @brief Test that summarize aggregates available per-step artifacts into JSON.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(
        [
            "summarize",
            "--run-dir",
            str(run_dir),
            "--latest",
            "--snapshot-rows",
            "1",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["run_id"] == "demo_run"
    assert payload["step"] == 10
    assert payload["continuity"]["available"] is True
    assert payload["continuity"]["max_abs_divergence"] == 2.5e-03
    assert payload["momentum"]["blocks"][0]["pseudo_iterations"] == 4
    assert payload["momentum"]["blocks"][0]["status"] == "accepted"
    assert payload["momentum"]["blocks"][0]["accepted_count"] == 1
    assert payload["momentum"]["blocks"][0]["rejected_count"] == 0
    assert payload["momentum"]["blocks"][0]["cfl_eff_after"] == pytest.approx(2.5)
    assert payload["momentum"]["blocks"][0]["trial_ratio"] == pytest.approx(1.0)
    assert payload["poisson"]["blocks"][0]["iterations"] == 7
    assert payload["particles"]["total_particles"] == 120
    assert payload["particles"]["lost_particles"] == 2
    assert payload["particles"]["lost_particles_cumulative"] == 7
    assert payload["profiling"]["available"] is True
    assert payload["profiling"]["functions"][0]["function"] == "AdvanceSimulation"
    assert payload["particle_snapshot"]["available"] is True
    assert payload["particle_snapshot"]["sampled_rows"] == 3
    assert len(payload["particle_snapshot"]["preview_rows"]) == 1
    assert payload["particle_snapshot"]["cadence"]["particle_console_output_frequency"] == 2
    assert payload["particle_snapshot"]["speed"]["max"] == 3.0
    assert payload["particle_snapshot"]["sampled_distribution"]["unique_cells"] == 2
    assert payload["particle_snapshot"]["sampled_distribution"]["duplicate_cells"] == 1
    assert payload["particle_snapshot"]["sampled_distribution"]["rank_counts"] == {"0": 1, "1": 2}
    assert payload["particle_snapshot"]["weights"]["component_0"]["min"] == 0.5
    assert payload["particle_snapshot"]["checks"]["duplicate_pid_count"] == 0
    assert payload["particle_snapshot"]["top_speeds"][0]["pid"] == 101
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["available"] is True
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["previous_step"] == 8
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["matched_pids"] == 2
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["rank_migrations"] == 0
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["cell_changes"] == 2
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["new_count"] == 1
    assert payload["particle_snapshot"]["delta_from_previous_snapshot"]["gone_count"] == 0


def test_summarize_newton_krylov_success_and_failure(tmp_path):
    """!
    @brief Newton summaries expose nonlinear counts and rollback without pseudo-iteration labels.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(
        tmp_path, name="newton_run", include_summary_logs=False, include_particle_snapshot=False
    )
    summary_path = run_dir / "logs" / "Momentum_Solver_Newton_Krylov_Summary_Block_0.log"
    summary_path.write_text(
        "\n".join(
            [
                "# step | block | solver | Jacobian | preconditioner | SNES reason | reason code | Newton iterations | residual evaluations | Krylov iterations | initial nonlinear norm | final nonlinear norm | state",
                "step: 10 | block: 0 | solver: Newton Krylov | Jacobian: finite_difference / matrix_free | Preconditioner: none | reason: CONVERGED_FNORM_ABS | reason_code: 2 | newton: 0 | evals: 1 | krylov: 0 | initial: 0.0000000000000000e+00 | final: 0.0000000000000000e+00 | state: committed",
                "step: 11 | block: 0 | solver: Newton Krylov | Jacobian: finite_difference / matrix_free | Preconditioner: frozen_momentum_jacobian / point_block | reason: DIVERGED_MAX_IT | reason_code: -5 | newton: 3 | evals: 8 | krylov: 12 | initial: 1.0000000000000000e+00 | final: 2.5000000000000000e-01 | state: rolled_back",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    success = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--step", "10", "--format", "json"], cwd=tmp_path
    )
    assert success.returncode == 0, success.stderr
    row = json.loads(success.stdout)["momentum"]["blocks"][0]
    assert row == {
        "block": 0,
        "final_norm": 0.0,
        "initial_norm": 0.0,
        "krylov_iterations": 0,
        "newton_iterations": 0,
        "reason": "CONVERGED_FNORM_ABS",
        "reason_code": 2,
        "residual_evaluations": 1,
        "solver": "Newton Krylov",
        "state": "committed",
    }

    failure = run_picurv(["summarize", "--run-dir", str(run_dir), "--latest"], cwd=tmp_path)
    assert failure.returncode == 0, failure.stderr
    assert "solver=Newton Krylov" in failure.stdout
    assert "newton=3 krylov=12 evals=8" in failure.stdout
    assert "reason=DIVERGED_MAX_IT state=rolled_back" in failure.stdout
    assert "PseudoIter" not in failure.stdout


def test_summarize_preserves_old_jameson_rows_without_trial_metadata(tmp_path):
    """!
    @brief The Newton parser addition keeps the older Jameson row shape readable.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    log_dir = tmp_path / "logs"
    log_dir.mkdir()
    (log_dir / "Momentum_Solver_Convergence_History_Block_0.log").write_text(
        "Step: 7 | PseudoIter(k): 2 | dtau: 1.000000e-02 | cfl_eff: 0.5000 | "
        "|dUk|: 1.000000e-06 | |dUk|/|dU0|: 2.000000e-03 | "
        "|Rk|: 3.000000e-05 | |Rk|/|R0|: 4.000000e-02\n",
        encoding="utf-8",
    )
    rows, _, _ = picurv._parse_momentum_convergence_logs(str(log_dir))
    assert rows[7][0]["pseudo_iterations"] == 2
    assert rows[7][0]["status"] is None
    assert rows[7][0]["residual_norm"] == pytest.approx(3.0e-5)


def test_summarize_overview_json_succeeds_without_runtime_artifacts(tmp_path):
    """!
    @brief Test that config-only overview does not require timestep artifacts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--overview", "--format", "json"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["run_overview"]["run_id"] == "demo_run"
    assert set(payload["configuration"]) == {"case", "solver", "monitor"}
    assert payload["configuration"]["case"]["properties"]["reynolds_number"] == pytest.approx(200.0)
    assert payload["configuration"]["case"]["run_control"]["dt_nondimensional"] == pytest.approx(0.04)
    assert payload["configuration"]["solver"]["momentum"]["type"] == "DUALTIME_PICARD_JAMESON_RK"
    assert payload["configuration"]["monitor"]["profiling"]["mode"] == "selected"
    assert "step" not in payload


def test_summarize_config_selectors_are_additive_without_health(tmp_path):
    """!
    @brief Test that explicit config selectors combine without requesting timestep health.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--case", "--solver", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert set(payload["configuration"]) == {"case", "solver"}
    assert "run_overview" not in payload
    assert "step" not in payload


def test_summarize_overview_and_latest_combines_config_and_health(tmp_path):
    """!
    @brief Test that overview and timestep-health selectors combine additively.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--overview", "--latest", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["step"] == 10
    assert payload["continuity"]["available"] is True
    assert payload["run_overview"]["run_id"] == "demo_run"
    assert set(payload["configuration"]) == {"case", "solver", "monitor"}


def test_summarize_selected_missing_config_fails_cleanly(tmp_path):
    """!
    @brief Test that an explicitly selected missing copied config produces a structured error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)
    (run_dir / "config" / "solver.yml").unlink()

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--solver"], cwd=tmp_path)

    assert result.returncode == 1
    assert "CFG_FILE_NOT_FOUND" in result.stderr
    assert "solver.yml" in result.stderr


def test_summarize_selected_malformed_config_fails_cleanly(tmp_path):
    """!
    @brief Test that an explicitly selected malformed copied config produces a structured error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)
    (run_dir / "config" / "solver.yml").write_text("strategy: [\n", encoding="utf-8")

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--solver"], cwd=tmp_path)

    assert result.returncode == 1
    assert "CFG_INVALID_VALUE" in result.stderr
    assert "solver.yml" in result.stderr


def test_summarize_overview_text_renders_dedicated_sections(tmp_path):
    """!
    @brief Test that overview text output renders dedicated configuration headings without health.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--overview"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    assert "RUN OVERVIEW" in result.stdout
    assert "CASE SUMMARY" in result.stdout
    assert "SOLVER SUMMARY" in result.stdout
    assert "MONITOR SUMMARY" in result.stdout
    assert "3D | 1 block(s) | Re=200" in result.stdout
    assert "Boundary Conditions" in result.stdout
    assert "Momentum Tolerances" in result.stdout
    assert "Dual-Time Pseudo-Time Controls" in result.stdout
    assert "Output Cadence" in result.stdout
    assert "strategy:" not in result.stdout
    assert "RUN STEP SUMMARY" not in result.stdout


def test_plot_gen_saves_normalized_time_history_request(tmp_path):
    """!
    @brief Test standalone plot.gen saves a normalized time-history request.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    request_path = tmp_path / "plot-request.json"
    output_path = tmp_path / "history.png"
    fake_python = create_fake_matplotlib(tmp_path)
    request_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "plot_type": "time_history",
                "series": "momentum.residual_norm",
                "title": "Momentum residual",
                "x_label": "Timestep",
                "y_label": "momentum.residual_norm",
                "y_scale": "log",
                "lines": [{"label": "block 0", "points": [[1, 0.1], [2, 0.01]]}],
                "fallback_output_path": str(tmp_path / "fallback.png"),
            }
        ),
        encoding="utf-8",
    )

    result = subprocess.run(
        [sys.executable, str(PLOT_GEN), "--input", str(request_path), "--output", str(output_path)],
        cwd=str(tmp_path),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PYTHONPATH": str(fake_python), "MPLBACKEND": "Agg"},
    )

    assert result.returncode == 0, result.stderr
    assert output_path.is_file()
    assert "Saved time-history plot" in result.stdout


def test_plot_gen_headless_stdin_uses_fallback_output(tmp_path):
    """!
    @brief Test standalone plot.gen reads stdin and saves its headless fallback.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    fallback_path = tmp_path / "fallback.png"
    fake_python = create_fake_matplotlib(tmp_path)
    request = {
        "schema_version": 1,
        "plot_type": "time_history",
        "series": "particles.total_particles",
        "lines": [{"label": "particles", "points": [[1, 10], [2, 12]]}],
        "fallback_output_path": str(fallback_path),
    }

    result = subprocess.run(
        [sys.executable, str(PLOT_GEN), "--input", "-"],
        cwd=str(tmp_path),
        input=json.dumps(request),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PYTHONPATH": str(fake_python), "MPLBACKEND": "Agg"},
    )

    assert result.returncode == 0, result.stderr
    assert fallback_path.is_file()
    assert "Saved time-history plot" in result.stdout


def test_plot_gen_rejects_malformed_request(tmp_path):
    """!
    @brief Test standalone plot.gen rejects malformed normalized input.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    request_path = tmp_path / "bad-request.json"
    request_path.write_text('{"schema_version": 1, "plot_type": "time_history", "lines": []}', encoding="utf-8")

    result = subprocess.run(
        [sys.executable, str(PLOT_GEN), "--input", str(request_path)],
        cwd=str(tmp_path),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 1
    assert "requires at least one line" in result.stderr


def test_plot_gen_reports_missing_matplotlib_with_install_command(tmp_path):
    """!
    @brief Test standalone plot.gen distinguishes a missing optional dependency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    request_path = tmp_path / "plot-request.json"
    broken_python = create_broken_matplotlib(tmp_path)
    request_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "plot_type": "time_history",
                "series": "continuity.net_flux",
                "lines": [{"label": "block 0", "points": [[1, 0.1]]}],
                "fallback_output_path": str(tmp_path / "fallback.png"),
            }
        ),
        encoding="utf-8",
    )

    result = subprocess.run(
        [sys.executable, str(PLOT_GEN), "--input", str(request_path)],
        cwd=str(tmp_path),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PYTHONPATH": str(broken_python)},
    )

    assert result.returncode == 3
    assert "plot.gen missing dependency" in result.stderr
    assert "Python dependency 'matplotlib'" in result.stderr
    assert "--force-reinstall matplotlib" in result.stderr


def test_plot_gen_reports_specific_missing_transitive_dependency(tmp_path):
    """!
    @brief Test standalone plot.gen names a missing matplotlib dependency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    request_path = tmp_path / "plot-request.json"
    broken_python = create_matplotlib_with_missing_dependency(tmp_path, "packaging")
    request_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "plot_type": "time_history",
                "series": "convergence.mean_ke",
                "lines": [{"label": "convergence", "points": [[1, 0.1]]}],
                "fallback_output_path": str(tmp_path / "fallback.png"),
            }
        ),
        encoding="utf-8",
    )

    result = subprocess.run(
        [sys.executable, str(PLOT_GEN), "--input", str(request_path)],
        cwd=str(tmp_path),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={**os.environ, "PYTHONPATH": str(broken_python)},
    )

    assert result.returncode == 3
    assert "Python dependency 'packaging'" in result.stderr
    assert "--force-reinstall packaging" in result.stderr


def test_summarize_list_plot_series_json_reports_available_histories(tmp_path):
    """!
    @brief Test summarize lists only plot series available in existing logs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--list-plot-series", "--format", "json"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    by_name = {item["series"]: item for item in payload["available_series"]}
    assert "momentum.residual_norm" in by_name
    assert "momentum.trial_ratio" in by_name
    assert "momentum.cfl_eff_after" in by_name
    assert "poisson.true_norm" in by_name
    assert "profiling.step_time_s" in by_name
    assert by_name["momentum.residual_norm"]["lines"][0]["label"] == "block 0"


def test_summarize_list_series_remains_a_hidden_compatibility_alias(tmp_path):
    """!
    @brief Test the former list-series spelling remains functional but undocumented.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--list-series", "--format", "json"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    assert "momentum.residual_norm" in result.stdout


def test_summarize_plot_saves_through_plot_gen(tmp_path):
    """!
    @brief Test summarize builds a normalized request and delegates saving to plot.gen.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)
    output_path = tmp_path / "momentum.png"
    fake_python = create_fake_matplotlib(tmp_path)

    result = run_picurv(
        [
            "summarize", "--run-dir", str(run_dir),
            "--plot", "momentum.residual_norm",
            "--plot-output", str(output_path),
        ],
        cwd=tmp_path,
        env={"PYTHONPATH": str(fake_python), "MPLBACKEND": "Agg"},
    )

    assert result.returncode == 0, result.stderr
    assert output_path.is_file()
    assert "Saved iteration-history plot" in result.stdout


def test_summarize_plot_reports_missing_matplotlib_as_dependency_error(tmp_path):
    """!
    @brief Test summarize reports missing matplotlib without misclassifying the configuration.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)
    broken_python = create_broken_matplotlib(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--plot", "momentum.residual_norm"],
        cwd=tmp_path,
        env={"PYTHONPATH": str(broken_python)},
    )

    assert result.returncode == 1
    assert "ERROR DEPENDENCY_MISSING" in result.stderr
    assert "key=plotting" in result.stderr
    assert "--force-reinstall matplotlib" in result.stderr
    assert "CFG_INVALID_VALUE" not in result.stderr


def test_summarize_exposes_les_coefficient_history_as_plot_series(tmp_path):
    """!
    @brief Test the LES coefficient log becomes a plottable summarize series.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_summary_run_dir(tmp_path)
    (run_dir / picurv.CANONICAL_RUN_PATHS["metrics"] / "les_coefficient.csv").write_text(
        "step,time,cs_effective,cs_mean,coefficient_mean,coefficient_rms,"
        "coefficient_min,coefficient_max,nu_t_mean,nu_t_max,nu_t_over_nu_mean,"
        "k_sgs_mean,backscatter_fraction,limited_fraction\n"
        "1,2.0e-03,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,1.0e-01,0.0,0.0\n"
        "2,4.0e-03,1.60e-01,1.61e-01,2.56e-02,1.0e-09,2.5e-02,2.6e-02,"
        "1.5e-04,3.8e-04,3.1e-02,1.1e-01,5.0e-02,0.0\n",
        encoding="utf-8",
    )

    context = picurv._build_summary_context(str(run_dir))
    records = picurv._collect_summary_plot_records(context)
    les_records = [record for record in records if record["source"] == "les"]

    assert len(les_records) == 2
    # cs_effective is the curve an LES run is judged on, so it has to be reachable.
    assert les_records[1]["values"]["cs_effective"] == pytest.approx(0.160)
    assert les_records[1]["values"]["backscatter_fraction"] == pytest.approx(0.05)
    assert les_records[1]["values"]["k_sgs_mean"] == pytest.approx(0.11)

    # The request carries both rows; the abscissa is physical time, not the step index.
    request = picurv._build_summary_plot_request(
        context, records, "les.cs_effective", None, False, None)
    points = request["lines"][0]["points"]
    assert [point[1] for point in points] == pytest.approx([0.0, 0.160])
    assert points[0][0] < points[1][0]


def test_summarize_exposes_driven_flow_history_as_plot_series(tmp_path):
    """!
    @brief Test the driven-flow controller log becomes a plottable summarize series.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_summary_run_dir(tmp_path)
    (run_dir / picurv.CANONICAL_RUN_PATHS["metrics"] / "driven_flow.csv").write_text(
        "step,time,direction,target_flux,measured_flux,cross_section_area,"
        "bulk_velocity,bulk_velocity_correction,driving_acceleration,physical_time\n"
        "1,5.0e-02,Z,2.0,2.0,2.0,1.0,-4.9e-14,0.0,5.0e-02\n"
        "2,1.0e-01,Z,2.0,1.974,2.0,0.987,1.3e-02,3.0e-02,1.0e-01\n",
        encoding="utf-8",
    )

    context = picurv._build_summary_context(str(run_dir))
    records = picurv._collect_summary_plot_records(context)
    driven = [record for record in records if record["source"] == "driven_flow"]

    assert len(driven) == 2
    # The force the flow received is what a driven channel's friction velocity follows from.
    assert driven[1]["values"]["driving_acceleration"] == pytest.approx(0.03)
    assert driven[1]["values"]["bulk_velocity"] == pytest.approx(0.987)
    request = picurv._build_summary_plot_request(
        context, records, "driven_flow.driving_acceleration", None, False, None)
    assert [point[1] for point in request["lines"][0]["points"]] == pytest.approx([0.0, 0.03])


def test_summarize_plots_profile_series_histories(tmp_path):
    """!
    @brief The profile_series reducer's histories become one plotted line per history file.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_summary_run_dir(tmp_path)
    histories = run_dir / picurv.CANONICAL_RUN_PATHS["statistics"] / "Field-abc"
    histories.mkdir(parents=True, exist_ok=True)
    (histories / "Field_profile_layer_history.csv").write_text(
        "step,time,layer_Ucat_mean_x.max_gradient_thickness,layer_Ucat_mean_x.momentum_thickness\n"
        "10,5.0,2.0,0.5\n20,10.0,4.0,1.0\n", encoding="utf-8")

    context = picurv._build_summary_context(str(run_dir))
    records = picurv._collect_summary_plot_records(context)
    assert len([record for record in records if record["source"] == "profile"]) == 2
    request = picurv._build_summary_plot_request(
        context, records, "profile.layer_Ucat_mean_x.max_gradient_thickness", None, False, None)
    assert len(request["lines"]) == 1
    assert [point[1] for point in request["lines"][0]["points"]] == pytest.approx([2.0, 4.0])
    # The abscissa is the history's own time column.
    assert [point[0] for point in request["lines"][0]["points"]] == pytest.approx([5.0, 10.0])


def _reducer_recipe(**task):
    """!
    @brief Build a post recipe with one window profile and one reducer task.
    @param[in] task Reducer task keys.
    @return Parsed post configuration.
    """
    return {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["stationary"], "homogeneous": ["i", "k"],
                             "outputs": ["mean", "reynolds_stress"], "formats": ["csv"]},
        "reducers": {"tasks": [{"task": "wall_profile", "source": "stationary", **task}]},
    }


@pytest.mark.parametrize(
    "task, fragment",
    [
        ({"task": "spectrum"}, "is unknown"),
        ({"source": "other"}, "'source' must name"),
        ({"wall_axis": "k"}, "must keep"),
        ({"friction_velocity": "body_force"}, "'reducers.tasks[0].value' must be a number"),
        ({"friction_velocity": "body_force", "value": float("inf")}, "'reducers.tasks[0].value' must be finite"),
        ({"friction_velocity": "guess"}, "'friction_velocity' must be one of"),
        ({"task": "cross_section"}, "keeping 2 direction"),
        ({"half_height": -0.5}, "'reducers.tasks[0].half_height' must be positive"),
        ({"half_height": True}, "'reducers.tasks[0].half_height' must be numeric"),
    ],
)
def test_post_reducer_validation_rejects(task, fragment):
    """!
    @brief Each reducer rule rejects with a message naming the cause.
    @param[in] task Reducer task overrides under test.
    @param[in] fragment Text the message must contain.
    """
    picurv = load_picurv_module()
    with pytest.raises(ValueError) as excinfo:
        picurv.normalize_post_reducers_config(_reducer_recipe(**task))
    assert fragment in str(excinfo.value)


def test_post_reducer_fold_is_read_as_a_boolean():
    """!
    @brief `fold: "false"` turns folding off rather than reading as a non-empty string; a non-boolean is refused.
    """
    picurv = load_picurv_module()
    recipe = _reducer_recipe(task="cross_section", wall_axis="i", fold="false")
    recipe["field_statistics"]["homogeneous"] = ["k"]
    assert picurv.normalize_post_reducers_config(recipe)["tasks"][0]["fold"] is False
    recipe["reducers"]["tasks"][0]["fold"] = "sometimes"
    with pytest.raises(ValueError, match="'reducers.tasks\\[0\\].fold' must be boolean"):
        picurv.normalize_post_reducers_config(recipe)


def test_post_reducers_leave_the_recipe_identity_and_finalize_after_fields(tmp_path):
    """!
    @brief Reducers do not move the recipe's home, and the finalizer runs them when selected.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    with_reducer = _reducer_recipe(friction_velocity="driven_flow")
    without = {key: value for key, value in with_reducer.items() if key != "reducers"}
    assert picurv.compute_post_recipe_id(with_reducer) == picurv.compute_post_recipe_id(without)
    assert picurv.normalize_post_reducers_config(with_reducer)["tasks"][0] == {
        "task": "wall_profile", "source": "stationary", "wall_axis": "j", "stream_axis": "k",
        "friction_velocity": "driven_flow"}

    command = picurv.build_post_finalize_command(str(tmp_path), str(tmp_path / "post.yml"), with_reducer)
    assert command[-1] == "reducers"
    assert picurv.build_post_finalize_command(str(tmp_path), str(tmp_path / "post.yml"), with_reducer,
                                              {"fields", "spectra"}) == []
    assert "reducers" in picurv.POST_STAGE_NAMES


def test_post_reducers_stage_reduces_every_profile_with_run_inputs(tmp_path):
    """!
    @brief The stage resolves viscosity, grid, window bounds and metrics from the run itself.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    (run_dir / "config" / "case.yml").write_text(
        "run_control: {dt_physical: 0.5}\n"
        "properties:\n  scaling: {length_ref: 1.0, velocity_ref: 1.0}\n"
        "  fluid: {density: 1.0, viscosity: 0.01}\n", encoding="utf-8")
    (run_dir / "inputs" / "grid").mkdir(parents=True)
    x, y, z = [0.0, 0.5, 1.0], [0.0, 0.5, 1.0, 1.5, 2.0], [0.0, 1.0]
    rows = [f"{xi} {yj} {zk}" for zk in z for yj in y for xi in x]
    (run_dir / "inputs" / "grid" / "grid.run").write_text(
        "PICGRID\n1\n3 5 2\n" + "\n".join(rows) + "\n", encoding="utf-8")
    post_cfg, _ = picurv.apply_canonical_post_paths(_reducer_recipe(friction_velocity="driven_flow"), str(run_dir))
    post_cfg["reducers"]["tasks"].append({"task": "profile_series", "source": "stationary"})
    prefix = run_dir / post_cfg["_picurv_paths"]["field_statistics_prefix"]
    prefix.parent.mkdir(parents=True)
    header = "j,x,y,z," + ",".join([f"stationary_Ucat_mean_{c}" for c in "xyz"]
                                   + [f"stationary_Ucat_R_{p}" for p in ("xx", "xy", "xz", "yy", "yz", "zz")])
    lines = [header] + [f"{j},0,{yc},0,0,0,{yc * (2 - yc)},0,0,0,0,0,0.01"
                        for j, yc in enumerate((0.25, 0.75, 1.25, 1.75))]
    for step in (4, 8):
        (prefix.parent / f"{prefix.name}_profile_stationary_{step}.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
        bundle = run_dir / picurv.CANONICAL_RUN_PATHS["output"] / "checkpoints" / f"step_{step:0{picurv.CHECKPOINT_STEP_WIDTH}d}"
        bundle.mkdir(parents=True)
        (bundle / "checkpoint.meta").write_text(
            "-checkpoint_statistics_window_count 1\n-checkpoint_statistics_window_0_name stationary\n"
            "-checkpoint_statistics_window_0_effective_start 0\n-checkpoint_statistics_window_0_effective_end 10\n",
            encoding="utf-8")
    metrics = run_dir / picurv.CANONICAL_RUN_PATHS["metrics"]
    metrics.mkdir(parents=True)
    (metrics / "driven_flow.csv").write_text("step,time,driving_acceleration\n1,1.0,0.04\n2,2.0,0.04\n",
                                             encoding="utf-8")

    written = picurv.run_post_reducers_stage(str(run_dir), post_cfg, quiet=True)
    assert len(written) == 3
    profile = [path for path in written if path.endswith("_wall_profile_stationary_8.csv")]
    # u_tau = sqrt(<a> h) with h half the 2.0 wall distance from the grid.
    assert open(profile[0], encoding="utf-8").readline().startswith("# u_tau = 2.0000000000e-01")
    history = [path for path in written if path.endswith("_history.csv")][0]
    content = open(history, encoding="utf-8").read().splitlines()
    assert content[0].startswith("step,time,stationary_Ucat_mean_x.max")
    assert [line.split(",")[:2] for line in content[1:]] == [["4", "2.0"], ["8", "4.0"]]


def test_post_reducers_stage_reads_metrics_across_a_branched_lineage(tmp_path):
    """!
    @brief A window carried into a branched run averages its ancestors' metrics up to the branch.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    (run_dir / "config" / "case.yml").write_text(
        "run_control: {dt_physical: 0.5}\n"
        "properties:\n  scaling: {length_ref: 1.0, velocity_ref: 1.0}\n"
        "  fluid: {density: 1.0, viscosity: 0.01}\n", encoding="utf-8")
    (run_dir / "inputs" / "grid").mkdir(parents=True)
    x, y, z = [0.0, 0.5, 1.0], [0.0, 0.5, 1.0, 1.5, 2.0], [0.0, 1.0]
    rows = [f"{xi} {yj} {zk}" for zk in z for yj in y for xi in x]
    (run_dir / "inputs" / "grid" / "grid.run").write_text(
        "PICGRID\n1\n3 5 2\n" + "\n".join(rows) + "\n", encoding="utf-8")
    post_cfg, _ = picurv.apply_canonical_post_paths(_reducer_recipe(friction_velocity="driven_flow"), str(run_dir))
    post_cfg["reducers"]["tasks"].append({"task": "profile_series", "source": "stationary"})
    prefix = run_dir / post_cfg["_picurv_paths"]["field_statistics_prefix"]
    prefix.parent.mkdir(parents=True)
    header = "j,x,y,z," + ",".join([f"stationary_Ucat_mean_{c}" for c in "xyz"]
                                   + [f"stationary_Ucat_R_{p}" for p in ("xx", "xy", "xz", "yy", "yz", "zz")])
    lines = [header] + [f"{j},0,{yc},0,0,0,{yc * (2 - yc)},0,0,0,0,0,0.01"
                        for j, yc in enumerate((0.25, 0.75, 1.25, 1.75))]
    for step in (4, 8):
        (prefix.parent / f"{prefix.name}_profile_stationary_{step}.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
        bundle = run_dir / picurv.CANONICAL_RUN_PATHS["output"] / "checkpoints" / f"step_{step:0{picurv.CHECKPOINT_STEP_WIDTH}d}"
        bundle.mkdir(parents=True)
        (bundle / "checkpoint.meta").write_text(
            "-checkpoint_statistics_window_count 1\n-checkpoint_statistics_window_0_name stationary\n"
            "-checkpoint_statistics_window_0_effective_start 0\n-checkpoint_statistics_window_0_effective_end 10\n",
            encoding="utf-8")
    metrics = run_dir / picurv.CANONICAL_RUN_PATHS["metrics"]
    metrics.mkdir(parents=True)
    (metrics / "driven_flow.csv").write_text("step,time,driving_acceleration\n9,9.0,0.04\n",
                                             encoding="utf-8")
    # The parent ran past the step-3 checkpoint the run branched from; those rows are
    # not this run's history and must not enter the average.
    parent = tmp_path / "parent"
    (parent / picurv.CANONICAL_RUN_PATHS["metrics"]).mkdir(parents=True)
    (parent / picurv.CANONICAL_RUN_PATHS["metrics"] / "driven_flow.csv").write_text(
        "step,time,driving_acceleration\n1,1.0,0.04\n3,3.0,0.04\n5,5.0,9.0\n", encoding="utf-8")
    (parent / "manifest.json").write_text(json.dumps({"run_id": "parent", "lineage": {"relationship": "root"}}),
                                          encoding="utf-8")
    (run_dir / "manifest.json").write_text(json.dumps({
        "run_id": "run", "lineage": {"relationship": "branch", "parent_run_id": "parent",
                                     "parent_path": str(parent), "checkpoint_step": 3,
                                     "statistics_state": "carry"}}), encoding="utf-8")

    written = picurv.run_post_reducers_stage(str(run_dir), post_cfg, quiet=True)
    assert len(written) == 3
    # sqrt(0.04 * 1): the parent's rows to step 3 and the run's own, never the 9.0.
    profile = [path for path in written if path.endswith("_wall_profile_stationary_8.csv")]
    # u_tau = sqrt(<a> h) with h half the 2.0 wall distance from the grid.
    assert open(profile[0], encoding="utf-8").readline().startswith("# u_tau = 2.0000000000e-01")



def test_summarize_plot_request_uses_latest_continuation_segment_and_last_window(tmp_path):
    """!
    @brief Test plot requests use only the latest continuation segment and last-N records.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_summary_continue_append_run_dir(tmp_path)
    context = picurv._build_summary_context(str(run_dir))
    records = picurv._collect_summary_plot_records(context)

    full_request = picurv._build_summary_plot_request(context, records, "momentum.residual_norm", None, False, None)
    last_request = picurv._build_summary_plot_request(context, records, "momentum.residual_norm", 1, False, None)

    # The latest physical step is a convergence curve over its nonlinear iterations,
    # rather than three values joined vertically at physical timestep coordinates.
    assert [point[0] for point in full_request["lines"][0]["points"]] == [59, 60]
    assert [point[0] for point in last_request["lines"][0]["points"]] == [60]
    assert full_request["plot_type"] == "iteration_history"
    assert full_request["x_label"] == "Nonlinear iteration"
    assert full_request["y_label"] == "Residual norm"
    assert full_request["y_scale"] == "log"

    for series in (
        "continuity.max_divergence",
        "particles.total_particles",
        "profiling.step_time_s",
        "convergence.mean_ke",
    ):
        request = picurv._build_summary_plot_request(context, records, series, None, False, None)
        assert request["x_label"] == "Physical time"
        assert all(
            line["points"] == sorted(line["points"], key=lambda point: point[0])
            for line in request["lines"]
        )

    catalog_names = {item["series"] for item in picurv._build_summary_plot_catalog(records)}
    assert "convergence.time" not in catalog_names

    effort = picurv._build_summary_plot_request(
        context, records, "momentum.pseudo_iterations", None, False, None
    )
    assert effort["x_label"] == "Physical time"
    assert [point[1] for point in effort["lines"][0]["points"]] == [55, 60]

    poisson_residual = picurv._build_summary_plot_request(
        context, records, "poisson.true_norm", None, False, None
    )
    assert poisson_residual["plot_type"] == "iteration_history"
    assert poisson_residual["x_label"] == "Linear iteration"
    assert [point[0] for point in poisson_residual["lines"][0]["points"]] == [60]

    poisson_effort = picurv._build_summary_plot_request(
        context, records, "poisson.iterations", None, False, None
    )
    assert poisson_effort["x_label"] == "Physical time"
    assert [point[1] for point in poisson_effort["lines"][0]["points"]] == [55, 60]


def test_spectrum_plot_request_selects_representative_states_and_report_labels(tmp_path):
    """!
    @brief Spectrum plots retain representative endpoint states without overcrowding.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    picurv.ensure_run_layout(str(run_dir))
    spectra_dir = run_dir / picurv.CANONICAL_RUN_PATHS["spectra"]
    spectrum_path = spectra_dir / "Spectrum_shell_spectrum_Ucat_block0000_continuum.csv"
    rows = ["step,time,k,energy"]
    for step in range(10):
        for wavenumber in (1.0, 2.0, 4.0):
            rows.append(f"{step},{0.1 * step:g},{wavenumber:g},{1.0 / ((step + 1) * wavenumber):g}")
    spectrum_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
    (spectra_dir / "initial_condition_spectrum.csv").write_text(
        "k,energy\n1,1\n2,0.5\n4,0.25\n", encoding="utf-8"
    )

    request = picurv._build_spectrum_plot_request(
        {"run_dir": str(run_dir)}, "", True, False, None
    )

    assert request["plot_type"] == "spectrum"
    assert request["title"] == "Turbulent kinetic-energy spectrum"
    assert request["x_label"] == "Wavenumber, k"
    assert request["y_label"] == "Energy spectrum, E(k)"
    assert request["window"]["available_steps"] == 10
    assert request["window"]["selected_steps"] == [0, 2, 4, 5, 7, 9]
    assert request["lines"][0]["role"] == "reference"
    assert request["lines"][-1]["role"] == "latest"
    assert len(request["lines"]) == 7


def test_spectrum_plot_request_finds_spectra_in_recipe_directories(tmp_path):
    """!
    @brief Spectra a post recipe wrote into its own subdirectory are plottable.

    @details Post recipes write spectra under a per-recipe directory; the plot request
             used to look only at the top of the spectra directory and reported none.
             Identical task names from two recipes are told apart by their recipe path.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    picurv.ensure_run_layout(str(run_dir))
    spectra_dir = run_dir / picurv.CANONICAL_RUN_PATHS["spectra"]
    name = "Spectrum_shell_spectrum_Ucat_block0000_continuum.csv"
    for recipe in ("dit-aaaa", "dit-bbbb"):
        (spectra_dir / recipe).mkdir(parents=True)
        (spectra_dir / recipe / name).write_text("step,time,k,energy\n0,0,2,0.0625\n", encoding="utf-8")

    with pytest.raises(ValueError, match="matched 2 files"):
        picurv._build_spectrum_plot_request({"run_dir": str(run_dir)}, "Ucat", False, False, None)
    request = picurv._build_spectrum_plot_request({"run_dir": str(run_dir)}, "bbbb", False, False, None)
    assert request["series"] == name[: -len(".csv")]
    assert request["lines"][0]["points"] == [[2.0, 0.0625]]


def test_summarize_plot_rejects_incompatible_selector_and_json(tmp_path):
    """!
    @brief Test plot mode rejects incompatible summary selectors and JSON rendering.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    combined = run_picurv(["summarize", "--run-dir", str(run_dir), "--plot", "momentum.residual_norm", "--latest"], cwd=tmp_path)
    json_plot = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--plot", "momentum.residual_norm", "--format", "json"],
        cwd=tmp_path,
    )

    assert combined.returncode == 2
    assert "Plot discovery and --plot cannot be combined" in combined.stderr
    assert json_plot.returncode == 2
    assert "does not support --format json" in json_plot.stderr


def test_summarize_plot_rejects_unavailable_series_and_invalid_last(tmp_path):
    """!
    @brief Test plot mode rejects unavailable qualified series and invalid windows.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    unavailable = run_picurv(["summarize", "--run-dir", str(run_dir), "--plot", "momentum.not_real"], cwd=tmp_path)
    invalid_last = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--plot", "momentum.residual_norm", "--last", "0"],
        cwd=tmp_path,
    )

    assert unavailable.returncode == 1
    assert "Use --list-plot-series" in unavailable.stderr
    assert invalid_last.returncode == 2
    assert "--last must be a positive integer" in invalid_last.stderr


def test_summarize_latest_uses_chronological_append_order_for_continue_run(tmp_path):
    """!
    @brief Test that --latest follows append order rather than the largest historical timestep.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_continue_append_run_dir(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--latest", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["step"] == 2060
    assert payload["selected_via"] == "latest_available"
    assert payload["continuity"]["blocks"][0]["max_divergence"] == 6.0e-05
    assert payload["particles"]["total_particles"] == 160
    assert payload["momentum"]["blocks"][0]["pseudo_iterations"] == 60
    assert payload["momentum"]["blocks"][0]["status"] == "accepted"
    assert payload["momentum"]["blocks"][0]["accepted_count"] == 1
    assert payload["momentum"]["blocks"][0]["rejected_count"] == 1
    assert payload["momentum"]["blocks"][0]["cfl_eff_after"] == pytest.approx(0.6)
    assert payload["momentum"]["blocks"][0]["trial_ratio"] == pytest.approx(1.0)
    assert payload["poisson"]["blocks"][0]["iterations"] == 60
    assert payload["profiling"]["total_logged_step_time_s"] == pytest.approx(0.6)
    assert payload["convergence"]["mean_speed"] == 6.0


def test_summarize_max_step_preserves_highest_timestep_lookup(tmp_path):
    """!
    @brief Test that --max-step preserves the old largest-timestep summary behavior.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_continue_append_run_dir(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--max-step", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["step"] == 2422
    assert payload["selected_via"] == "max_step"
    assert payload["particles"]["total_particles"] == 242
    assert payload["momentum"]["blocks"][0]["pseudo_iterations"] == 24
    assert payload["momentum"]["blocks"][0]["status"] == "accepted"
    assert payload["momentum"]["blocks"][0]["accepted_count"] == 1
    assert payload["momentum"]["blocks"][0]["rejected_count"] == 0


def test_summarize_explicit_step_uses_newest_duplicate_occurrence(tmp_path):
    """!
    @brief Test that explicit duplicate-step summaries use the latest appended occurrence.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_continue_append_run_dir(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--step", "2055", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["step"] == 2055
    assert payload["selected_via"] == "explicit"
    assert payload["continuity"]["max_abs_divergence"] == 6.5e-05
    assert payload["continuity"]["blocks"][0]["max_divergence"] == 5.5e-05
    assert payload["continuity"]["blocks"][1]["max_divergence"] == 6.5e-05
    assert payload["particles"]["total_particles"] == 155
    assert payload["momentum"]["blocks"][0]["pseudo_iterations"] == 55
    assert payload["momentum"]["blocks"][0]["status"] == "accepted"
    assert payload["momentum"]["blocks"][0]["accepted_count"] == 2  # step 2055 accepted in both pre- and post-continuation segments
    assert payload["momentum"]["blocks"][0]["rejected_count"] == 0
    assert payload["poisson"]["blocks"][0]["iterations"] == 55
    assert payload["profiling"]["total_logged_step_time_s"] == pytest.approx(0.99)
    assert payload["convergence"]["mean_speed"] == 5.5


def test_summarize_latest_chronological_falls_back_without_continuity(tmp_path):
    """!
    @brief Test that non-continuity artifacts can drive chronological latest selection.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_continue_append_run_dir(tmp_path, include_continuity=False)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--latest", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["step"] == 2060
    assert payload["continuity"]["available"] is False
    assert payload["particles"]["total_particles"] == 160
    assert payload["momentum"]["blocks"][0]["pseudo_iterations"] == 60
    assert payload["momentum"]["blocks"][0]["status"] == "accepted"
    assert payload["momentum"]["blocks"][0]["accepted_count"] == 1
    assert payload["momentum"]["blocks"][0]["rejected_count"] == 1


def test_summarize_text_output_renders_human_readable_sections(tmp_path):
    """!
    @brief Test that summarize text output renders the main summary sections.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--latest"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    assert "RUN STEP SUMMARY" in result.stdout
    assert "Step            : 10 (latest_available)" in result.stdout
    assert "Particle Snapshot (sampled):" in result.stdout
    assert "lost(step/total)=2/7" in result.stdout
    assert "Profiling:" in result.stdout


def test_summarize_invalid_step_fails_with_available_step_hint(tmp_path):
    """!
    @brief Test that summarize rejects explicit steps missing from the available artifacts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--step", "999", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 1
    assert "Requested step 999 is not present" in result.stderr
    assert "Available steps include" in result.stderr


def test_summarize_missing_run_artifacts_fails_cleanly(tmp_path):
    """!
    @brief Test that summarize fails when no summary-capable runtime artifacts exist.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_summary_logs=False, include_particle_snapshot=False)

    result = run_picurv(["summarize", "--run-dir", str(run_dir), "--latest"], cwd=tmp_path)

    assert result.returncode == 1
    assert "No summary-capable run artifacts were found" in result.stderr


def test_summarize_no_snapshot_reports_snapshot_unavailable(tmp_path):
    """!
    @brief Test that summarize reports unavailable particle snapshots when cadence is enabled but no stream log exists.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_particle_snapshot=False)

    result = run_picurv(
        ["summarize", "--run-dir", str(run_dir), "--latest", "--format", "json"],
        cwd=tmp_path,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["particle_snapshot"]["available"] is False
    assert payload["profiling"]["available"] is True


def test_dry_run_restart_from_missing_run_dir_fails(tmp_path):
    """!
    @brief Test that --restart-from with a nonexistent directory fails.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()

    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    case_cfg["run_control"]["start_step"] = 3
    solver_cfg.setdefault("operation_mode", {})
    solver_cfg["operation_mode"]["eulerian_field_source"] = "load"

    case_path = tmp_path / "case_restart_missing.yml"
    solver_path = tmp_path / "solver_restart_missing.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)
    picurv.write_yaml_file(str(solver_path), solver_cfg)

    result = run_picurv(
        [
            "run",
            "--solve",
            "--restart-from",
            str(tmp_path / "does_not_exist"),
            "--case",
            str(case_path),
            "--solver",
            str(solver_path),
            "--monitor",
            str(valid / "monitor.yml"),
            "--dry-run",
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 1
    assert "does not exist" in result.stderr


def test_post_process_run_dir_missing_config_inputs_fails(tmp_path):
    """!
    @brief Test that post process run dir missing config inputs fails.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    run_dir = tmp_path / "broken_run"
    (run_dir / "config").mkdir(parents=True)

    result = run_picurv(
        [
            "run",
            "--post-process",
            "--run-dir",
            str(run_dir),
            "--post",
            str(valid / "post.yml"),
        ],
        cwd=tmp_path,
    )

    assert result.returncode == 1
    assert "Could not automatically identify required config files" in result.stderr


def test_programmatic_grid_cell_counts_translate_to_node_counts(tmp_path):
    """!
    @brief Test that programmatic grid cell counts translate to node counts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "programmatic_grid_translation"
    run_dir.mkdir()
    (run_dir / "config").mkdir()

    control_path = Path(
        picurv.generate_solver_control_file(
            str(run_dir),
            "programmatic_grid_translation",
            {
                "case": case_cfg,
                "solver": solver_cfg,
                "monitor": monitor_cfg,
                "case_path": str(valid / "case.yml"),
                "solver_path": str(valid / "solver.yml"),
                "monitor_path": str(valid / "monitor.yml"),
            },
            1,
            {"whitelist": "whitelist.run", "profile": "profile.run"},
        )
    )
    content = control_path.read_text(encoding="utf-8")

    assert "-im 9" in content
    assert "-jm 9" in content
    assert "-km 17" in content
    assert "-walltime_guard_enabled" not in content


def test_parse_slurm_time_limit_to_seconds_supports_common_formats():
    """!
    @brief Test that Slurm time parsing supports common scheduler formats.
    """
    picurv = load_picurv_module()

    assert picurv.parse_slurm_time_limit_to_seconds("15") == 900
    assert picurv.parse_slurm_time_limit_to_seconds("10:30") == 630
    assert picurv.parse_slurm_time_limit_to_seconds("01:02:03") == 3723
    assert picurv.parse_slurm_time_limit_to_seconds("2-03") == 183600
    assert picurv.parse_slurm_time_limit_to_seconds("2-03:04") == 183840
    assert picurv.parse_slurm_time_limit_to_seconds("2-03:04:05") == 183845


def test_resolve_walltime_guard_policy_defaults_for_slurm_cluster():
    """!
    @brief Test that omitted Slurm walltime guard config resolves to built-in defaults.
    """
    picurv = load_picurv_module()
    policy = picurv.resolve_walltime_guard_policy(
        {
            "scheduler": {"type": "slurm"},
            "resources": {"time": "00:10:00"},
            "execution": {},
        }
    )

    assert policy == {
        "enabled": True,
        "warmup_steps": 10,
        "multiplier": 2.0,
        "min_seconds": 60.0,
        "estimator_alpha": 0.35,
    }


def test_grid_gen_exports_node_counts_from_cell_inputs(tmp_path):
    """!
    @brief Test that grid gen exports node counts from cell inputs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    output_path = tmp_path / "tiny_grid.picgrid"
    result = subprocess.run(
        [
            sys.executable,
            str(REPO_ROOT / "generators" / "grid.gen"),
            "box",
            "--ncells-i",
            "2",
            "--ncells-j",
            "2",
            "--ncells-k",
            "2",
            "--no-show-stats",
            "--no-write-vtk",
            "--output",
            str(output_path),
        ],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
            env={**os.environ, "PICURV_DIR": str(REPO_ROOT)},
    )

    assert result.returncode == 0, result.stderr
    lines = output_path.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "PICGRID"
    assert lines[1] == "1"
    assert lines[2] == "3 3 3"


def test_generate_solver_control_file_applies_top_level_da_processors_for_file_grid(tmp_path):
    """!
    @brief Test that file-grid mode accepts top-level DMDA processor layout hints.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    # Large enough that two ranks per axis still hold the stencil width at the coarsest
    # of the fixture's three multigrid levels; a 3-node grid would abort in grid setup.
    grid_file = write_canonical_picgrid(tmp_path / "grid.picgrid", dims=(9, 9, 9))
    case_cfg["grid"] = {
        "mode": "file",
        "source_file": str(grid_file),
        "da_processors_x": 1,
        "da_processors_y": 2,
        "da_processors_z": 2,
    }
    case_path = tmp_path / "case_file_grid.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    run_dir = tmp_path / "run_file_grid"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        4,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-da_processors_x 1" in content
    assert "-da_processors_y 2" in content
    assert "-da_processors_z 2" in content


def test_da_processor_layout_mismatch_explains_how_to_fix_it():
    """!
    @brief Ensure an incompatible explicit DMDA layout gives an actionable error.
    """
    picurv = load_picurv_module()

    with pytest.raises(ValueError) as error:
        picurv.append_grid_da_processor_layout(
            [],
            {
                "da_processors_x": 8,
                "da_processors_y": 10,
                "da_processors_z": 6,
            },
            768,
        )

    message = str(error.value)
    assert "grid.da_processors_x/y/z is 8 x 10 x 6 (product 480)" in message
    assert "requests 768 MPI processes" in message
    assert "remove all three settings to let PICurv choose" in message


_TML_SOLVER = {"poisson_solver": {"multigrid": {"levels": 3, "semi_coarsening": {"i": True}}}}
_TML_NODES = [[5, 49, 37]]


def test_auto_decomposition_keeps_a_thin_axis_whole_and_refuses_what_no_layout_fits():
    """!
    @brief The automatic decomposition cuts the least area among layouts grid setup accepts.
    @details The temporal mixing layer grid (4 x 48 x 36 cells, i periodic and uncoarsened,
             three multigrid levels) puts eight ranks on j and k only; 32 ranks fit no layout at
             the coarsest level, and the refusal names rank counts that do.
    """
    picurv = load_picurv_module()
    assert picurv.resolve_decomposition(8, {}, _TML_NODES, _TML_SOLVER, True)["layout"] == (1, 4, 2)
    assert picurv.resolve_decomposition(1, {}, _TML_NODES, _TML_SOLVER, True)["layout"] == (1, 1, 1)
    # A given layout that fails is reported under the name it was given by.
    cluster = {"execution": {"decomposition": {"i": 1, "j": 4, "k": 4}}}
    named = picurv.resolve_decomposition(16, {}, _TML_NODES, _TML_SOLVER, True, None, cluster)
    assert named["problems"][0].startswith("cluster.yml execution.decomposition.k = 4 is too many ranks")
    flags = picurv.resolve_decomposition(16, {}, _TML_NODES, _TML_SOLVER, True, (1, 4, 4))
    assert flags["problems"][0].startswith("--nk = 4 is too many ranks")
    refused = picurv.resolve_decomposition(32, {}, _TML_NODES, _TML_SOLVER, True)
    assert refused["layout"] is None
    assert "Rank counts that fit nearby: 16, 18, 24." in refused["problems"][0]
    unknown = picurv.resolve_decomposition(8, {}, None, _TML_SOLVER, True)
    assert unknown["layout"] is None and not unknown["problems"]


def test_decomposition_precedence_is_cli_then_cluster_then_deprecated_case_keys(capsys):
    """!
    @brief `--ni/--nj/--nk` beat cluster.yml, which beats the deprecated case.yml keys, which beat auto.
    @param[in] capsys Pytest output-capture fixture, for the deprecation warning.
    """
    picurv = load_picurv_module()
    legacy = {"da_processors_x": 1, "da_processors_y": 2, "da_processors_z": 4}
    cluster = {"execution": {"decomposition": {"i": 1, "j": 8, "k": 1}}}
    nodes = [[9, 65, 65]]
    resolve = picurv.resolve_decomposition
    assert resolve(8, legacy, nodes, None, False, (1, 1, 8), cluster)["source"] == "--ni/--nj/--nk"
    assert resolve(8, legacy, nodes, None, False, None, cluster)["layout"] == (1, 8, 1)
    capsys.readouterr()
    assert resolve(8, legacy, nodes, None, False)["layout"] == (1, 2, 4)
    assert "grid.da_processors_x/y/z is deprecated" in capsys.readouterr().err
    assert resolve(8, {}, nodes, None, False)["source"] == "auto"
    assert resolve(4, {}, nodes, None, False, (1, 1, 8))["problems"]
    bad = resolve(8, {}, nodes, None, False, None, {"execution": {"decomposition": {"i": 1, "j": 8}}})
    assert "needs positive integers i, j and k" in bad["problems"][0]


def test_rank_count_and_axis_counts_are_reconciled_on_the_command_line():
    """!
    @brief `-n` defaults to the product of `--ni/--nj/--nk`, to 1 without them, and must agree with them.
    @return None.
    """
    picurv = load_picurv_module()

    def normalized(num_procs=None, ni=None, nj=None, nk=None):
        """!
        @brief Normalize one set of `picurv run` rank arguments.
        @param[in] num_procs `-n`, or None.
        @param[in] ni `--ni`, or None.
        @param[in] nj `--nj`, or None.
        @param[in] nk `--nk`, or None.
        @return (rank count, decomposition tuple or None).
        """
        args = SimpleNamespace(num_procs=num_procs, ni=ni, nj=nj, nk=nk)
        picurv.normalize_decomposition_args(args)
        return args.num_procs, args.decomposition

    assert normalized() == (1, None)
    assert normalized(6) == (6, None)
    assert normalized(None, 1, 2, 3) == (6, (1, 2, 3))
    assert normalized(6, 1, 2, 3) == (6, (1, 2, 3))
    for bad in ((5, 1, 2, 3), (None, 1, 2, None), (None, 0, 2, 3)):
        with pytest.raises(SystemExit):
            normalized(*bad)


def test_post_recipe_carries_the_post_decomposition(tmp_path):
    """!
    @brief The post recipe states the postprocessor's layout when it runs on several ranks, and nothing serially.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    picurv.ensure_run_layout(str(run_dir))
    post_cfg = yaml.safe_load((FIXTURES / "valid" / "post.yml").read_text(encoding="utf-8"))
    sources = {"Post-Profile": str(FIXTURES / "valid" / "post.yml")}
    split = Path(picurv.generate_post_recipe_file(str(run_dir), "run", post_cfg, sources, None,
                                                  {"layout": (1, 2, 2), "source": "auto", "problems": []}))
    assert "da_processors = 1 2 2" in split.read_text(encoding="utf-8")
    serial = Path(picurv.generate_post_recipe_file(str(run_dir), "run", post_cfg, sources, None,
                                                   {"layout": (1, 1, 1), "source": "serial", "problems": []}))
    assert "da_processors" not in serial.read_text(encoding="utf-8")


def test_dry_run_reports_the_solver_and_post_decompositions():
    """!
    @brief `run --dry-run` reports both stages' layouts and blocks a rank count no layout fits.
    """
    valid = FIXTURES / "valid"
    base = ["run", "--solve", "--post-process", "--case", str(valid / "case.yml"),
            "--solver", str(valid / "solver.yml"), "--monitor", str(valid / "monitor.yml"),
            "--post", str(valid / "post.yml"), "--dry-run", "--format", "json"]
    explicit = run_picurv(base + ["--ni", "1", "--nj", "2", "--nk", "1"])
    assert explicit.returncode == 0, explicit.stderr
    payload = json.loads(explicit.stdout)
    assert payload["solver_num_procs_effective"] == 2
    assert payload["decomposition"]["layout"] == [1, 2, 1]
    assert payload["post_decomposition"]["source"] == "--ni/--nj/--nk"
    auto = json.loads(run_picurv(base + ["-n", "2"]).stdout)
    assert auto["decomposition"]["source"] == "auto"
    refused = run_picurv(base + ["-n", "64"])
    assert refused.returncode != 0
    assert len(json.loads(refused.stdout)["blocking"]) == 1


def test_a_run_refused_at_staging_reports_it_and_leaves_no_directory(tmp_path):
    """!
    @brief A real run with a rank count no layout fits fails as the dry run does, without a traceback.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    workspace = make_workspace(tmp_path)
    refused = run_picurv(["run", "--solve", "--case", str(valid / "case.yml"), "--solver", str(valid / "solver.yml"),
                          "--monitor", str(valid / "monitor.yml"), "-n", "64"], cwd=workspace)
    assert refused.returncode == 1
    assert "Traceback" not in refused.stderr
    assert "No decomposition of 64 ranks" in refused.stderr
    assert not list((workspace / "runs").glob("*"))


def test_a_recording_a_run_would_outlast_is_refused_by_the_plan_and_the_run(tmp_path):
    """!
    @brief The dry run blocks a recording shorter than the run, and the real run leaves no directory.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    workspace = make_workspace(tmp_path)
    (workspace / "recording.picslice").write_text("PICSLICE\n2\n2 2 1 1.0e-6\n" + "1.0\n" * 8, encoding="utf-8")
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    inlet = next(entry for entry in case_cfg["boundary_conditions"] if entry["type"] == "INLET")
    inlet.pop("constraints", None)
    inlet.update(handler="prescribed_velocity", source={"type": "file", "path": "recording.picslice"})
    case_path = workspace / "case.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")
    base = ["run", "--solve", "--case", str(case_path), "--solver", str(valid / "solver.yml"),
            "--monitor", str(valid / "monitor.yml")]

    plan = run_picurv(base + ["--dry-run", "--format", "json"], cwd=workspace)
    assert plan.returncode != 0
    assert any("repeat: true" in message for message in json.loads(plan.stdout)["blocking"])
    refused = run_picurv(base, cwd=workspace)
    assert refused.returncode == 1
    assert "Traceback" not in refused.stderr and "repeat: true" in refused.stderr
    assert not list((workspace / "runs").glob("*"))


def test_generate_solver_control_file_applies_top_level_da_processors_for_grid_gen(tmp_path):
    """!
    @brief Test that grid-gen mode accepts top-level DMDA processor layout hints.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["grid"] = {
        "mode": "grid_gen",
        "da_processors_x": 1,
        "da_processors_y": 2,
        "da_processors_z": 2,
        "generator": {
            "config_file": str(REPO_ROOT / "config" / "grids" / "coarse_square_tube_curved.cfg"),
            "grid_type": "sweep",
        },
    }
    case_path = tmp_path / "case_grid_gen.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    run_dir = tmp_path / "run_grid_gen"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        4,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-da_processors_x 1" in content
    assert "-da_processors_y 2" in content
    assert "-da_processors_z 2" in content


def test_generate_solver_control_file_reuses_grid_gen_grid_on_continue(tmp_path, monkeypatch):
    """!
    @brief Test that grid_gen continue mode reuses an existing staged grid.run.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {
            "config_file": str(tmp_path / "missing_grid.cfg"),
            "grid_type": "box",
        },
    }
    case_path = tmp_path / "case_grid_gen_continue.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    run_dir = tmp_path / "run_grid_gen_continue"
    config_dir = run_dir / "config"
    config_dir.mkdir(parents=True)
    staged_grid = run_dir / "inputs" / "grid" / "grid.run"
    staged_grid.parent.mkdir(parents=True)
    staged_grid.write_text("PICGRID\n1\n2 2 2\n", encoding="utf-8")

    def fail_grid_generator(*args, **kwargs):
        """!
        @brief Fail if the grid generator is invoked during continue reuse.
        @param[in] args Positional arguments supplied by the caller.
        @param[in] kwargs Keyword arguments supplied by the caller.
        """
        raise AssertionError("grid.gen should not run when continuing with staged grid.run")

    monkeypatch.setattr(picurv, "run_grid_generator", fail_grid_generator)

    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
        continue_mode=True,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert f"-grid_file {staged_grid}" in content
    assert "-continue_mode true" in content


def test_generate_solver_control_file_preserves_legacy_programmatic_da_processors(tmp_path):
    """!
    @brief Test that legacy nested programmatic da_processors remain supported.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["grid"]["programmatic_settings"]["da_processors_x"] = 1
    case_cfg["grid"]["programmatic_settings"]["da_processors_y"] = 2
    case_cfg["grid"]["programmatic_settings"]["da_processors_z"] = 2
    case_path = tmp_path / "case_programmatic_legacy.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    run_dir = tmp_path / "run_programmatic_legacy"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        4,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-da_processors_x 1" in content
    assert "-da_processors_y 2" in content
    assert "-da_processors_z 2" in content


def test_case_local_symlinked_picurv_prefers_local_binaries(tmp_path):
    """!
    @brief Test that case-local path-resolved picurv prefers local binaries.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_dir = tmp_path / "case_dir"
    case_dir.mkdir()

    for name in ("case.yml", "solver.yml", "monitor.yml", "post.yml"):
        shutil.copy2(valid / name, case_dir / name)

    (case_dir / "picurv").symlink_to(PICURV)
    for exe_name in ("simulator", "postprocessor"):
        exe_path = case_dir / exe_name
        exe_path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        exe_path.chmod(0o755)

    result = subprocess.run(
        [
            str(case_dir / "picurv"),
            "run",
            "--solve",
            "--post-process",
            "--case",
            "case.yml",
            "--solver",
            "solver.yml",
            "--monitor",
            "monitor.yml",
            "--post",
            "post.yml",
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=str(case_dir),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][0] == str(case_dir / "simulator")
    post_launch = payload["stages"]["post-process"]["launch_command"]
    assert post_launch[1].endswith("post_lock_wrapper.py")
    assert str(case_dir / "postprocessor") in post_launch


def test_case_local_copied_picurv_prefers_local_binaries(tmp_path):
    """!
    @brief Test that case local copied picurv prefers local binaries.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_dir = tmp_path / "copied_case_dir"
    case_dir.mkdir()

    for name in ("case.yml", "solver.yml", "monitor.yml", "post.yml"):
        shutil.copy2(valid / name, case_dir / name)

    shutil.copy2(PICURV, case_dir / "picurv")
    for exe_name in ("simulator", "postprocessor"):
        exe_path = case_dir / exe_name
        exe_path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        exe_path.chmod(0o755)

    result = subprocess.run(
        [
            str(case_dir / "picurv"),
            "run",
            "--solve",
            "--post-process",
            "--case",
            "case.yml",
            "--solver",
            "solver.yml",
            "--monitor",
            "monitor.yml",
            "--post",
            "post.yml",
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=str(case_dir),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
        env={
        **os.environ,
        "PICURV_DIR": str(REPO_ROOT),
        },
    )

    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][0] == str(case_dir / "simulator")
    post_launch = payload["stages"]["post-process"]["launch_command"]
    assert post_launch[1].endswith("post_lock_wrapper.py")
    assert str(case_dir / "postprocessor") in post_launch


def test_init_does_not_copy_any_binaries(tmp_path):
    """!
    @brief Test that init copies only template files, no binaries.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    fake_root = tmp_path / "fake_root"
    template_dir = fake_root / "examples" / "demo_case"
    bin_dir = fake_root / "bin"
    (fake_root / "src").mkdir(parents=True)
    (fake_root / "include").mkdir()
    (fake_root / "picurv_cli").mkdir()
    template_dir.mkdir(parents=True)
    bin_dir.mkdir(parents=True)
    (fake_root / "Makefile").write_text("all:\n\t@echo ok\n", encoding="utf-8")

    (template_dir / "case.yml").write_text("run_control:\n  start_step: 0\n", encoding="utf-8")
    for exe_name in ("picurv", "simulator", "postprocessor"):
        exe_path = bin_dir / exe_name
        exe_path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        exe_path.chmod(0o755)

    original_cwd = Path.cwd()
    work_dir = tmp_path / "work"
    work_dir.mkdir()

    try:
        os.chdir(work_dir)
        picurv.init_case(
            SimpleNamespace(
                template_name="demo_case",
                dest_name="demo_out",
                source_root=str(fake_root),
            )
        )
    finally:
        os.chdir(original_cwd)

    out_dir = work_dir / "demo_out"
    assert (out_dir / picurv.CASE_ORIGIN_METADATA_FILENAME).is_file()
    for exe_name in ("picurv", "simulator", "postprocessor"):
        assert not (out_dir / exe_name).exists()


def test_init_organizes_workspace_under_a_directory_named_runs(tmp_path):
    """!
    @brief Test that init canonicalizes a template whose destination path contains runs/ and studies/.
    @details The organizer skips the workspace's own runs/ and studies/ trees. It once tested the
             absolute path, so a workspace created under, for example, a cluster's .../runs/
             directory was left with its template files at the root and no config/case.yml.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    parent = tmp_path / "runs" / "studies"
    parent.mkdir(parents=True)
    original_cwd = Path.cwd()
    try:
        os.chdir(parent)
        picurv.init_case(
            SimpleNamespace(template_name="flat_channel", dest_name="flat", source_root=str(REPO_ROOT))
        )
    finally:
        os.chdir(original_cwd)

    workspace = parent / "flat"
    for role in ("case", "solver", "monitor", "post", "cluster"):
        assert (workspace / "config" / f"{role}.yml").is_file(), role
    assert sorted(p.name for p in workspace.glob("*.yml") if not p.name.startswith(".")) == []
    assert list((workspace / "config" / "studies").glob("*.yml"))


def test_sweep_continue_reads_the_study_snapshot_inside_a_workspace(tmp_path, monkeypatch):
    """!
    @brief `sweep --continue` resolves a staged study's base configs inside the study.
    @details Staging writes base_configs/<role>.yml snapshots into the study directory and
             records them relative to it. Continuation resolved them against the workspace
             instead, so every study staged in a workspace failed with
             `<workspace>/base_configs/case.yml` not found.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture.
    """
    picurv = load_picurv_module()
    monkeypatch.chdir(tmp_path)
    picurv.init_case(SimpleNamespace(template_name="flat_channel", dest_name="ws",
                                     source_root=str(REPO_ROOT)))
    workspace = tmp_path / "ws"
    monkeypatch.chdir(workspace)
    picurv.sweep_workflow(SimpleNamespace(
        study="config/studies/grid_independence_study.yml",
        cluster="config/cluster.yml",
        no_submit=True,
    ))
    study = next((workspace / "studies").iterdir())
    assert (study / "base_configs" / "case.yml").is_file()
    assert not (workspace / "base_configs").exists()

    picurv.sweep_continue_workflow(SimpleNamespace(
        study_dir=str(study), cluster=None, no_submit=True, auto_fetch=False,
    ))
    assert (study / "scheduler" / "submission_continue.json").is_file()


def test_init_pin_binaries_copies_simulator_and_postprocessor(tmp_path):
    """!
    @brief Test that init --pin-binaries copies simulator and postprocessor but not picurv.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    fake_root = tmp_path / "fake_root"
    template_dir = fake_root / "examples" / "demo_case"
    bin_dir = fake_root / "bin"
    (fake_root / "src").mkdir(parents=True)
    (fake_root / "include").mkdir()
    (fake_root / "picurv_cli").mkdir()
    template_dir.mkdir(parents=True)
    bin_dir.mkdir(parents=True)
    (fake_root / "Makefile").write_text("all:\n\t@echo ok\n", encoding="utf-8")

    (template_dir / "case.yml").write_text("run_control:\n  start_step: 0\n", encoding="utf-8")
    for exe_name in ("picurv", "simulator", "postprocessor"):
        exe_path = bin_dir / exe_name
        exe_path.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        exe_path.chmod(0o755)

    original_cwd = Path.cwd()
    work_dir = tmp_path / "work"
    work_dir.mkdir()

    try:
        os.chdir(work_dir)
        picurv.init_case(
            SimpleNamespace(
                template_name="demo_case",
                dest_name="pinned_out",
                source_root=str(fake_root),
                pin_binaries=True,
            )
        )
    finally:
        os.chdir(original_cwd)

    out_dir = work_dir / "pinned_out"
    assert (out_dir / picurv.CASE_ORIGIN_METADATA_FILENAME).is_file()
    for exe_name in ("simulator", "postprocessor"):
        assert (out_dir / exe_name).is_file()
        assert not (out_dir / exe_name).is_symlink()
    assert not (out_dir / "picurv").exists()


def test_empty_enabled_functions_omits_whitelist_and_uses_c_default(tmp_path):
    """!
    @brief Test that empty enabled functions omits whitelist and uses c default.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)

    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)

    assert monitor_files["whitelist"] is None
    assert not (run_dir / "config" / "whitelist.run").exists()
    assert (run_dir / "config" / "profile.run").is_file()

    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-whitelist_config_file" not in content
    assert "-profile_config_file" in content


def test_particle_console_output_frequency_defaults_to_data_output_frequency(tmp_path):
    """!
    @brief Test that particle console output frequency defaults to data output frequency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    # Set a cadence distinct from the fixture's own, so the assertion below shows the
    # particle cadence following it rather than coinciding with a shared default.
    monitor_cfg["io"]["data_output_frequency"] = 2
    monitor_cfg["io"].pop("particle_console_output_frequency", None)

    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-tio 2" in content
    assert "-particle_console_output_freq 2" in content


def test_validate_rejects_negative_particle_console_output_frequency(tmp_path):
    """!
    @brief Test that validate rejects negative particle console output frequency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg["io"]["particle_console_output_frequency"] = -1

    monitor_path = tmp_path / "monitor_invalid.yml"
    picurv.write_yaml_file(str(monitor_path), monitor_cfg)

    result = run_picurv(
        [
            "validate",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(monitor_path),
        ]
    )

    assert result.returncode == 1
    assert "particle_console_output_frequency" in result.stderr


def test_validate_rejects_grid_legacy_conversion_as_unsupported_key(tmp_path):
    """!
    @brief Test that validate rejects grid.legacy_conversion entirely; the feature is removed.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    case_cfg["grid"] = {
        "mode": "file",
        "source_file": str(valid / "case.yml"),
        "legacy_conversion": {"enabled": True},
    }
    case_path = tmp_path / "case_legacy_conversion.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 1
    assert "unsupported key at grid: 'legacy_conversion'" in result.stderr



def test_validate_rejects_conflicting_top_level_and_legacy_da_processors(tmp_path):
    """!
    @brief Test that conflicting processor-layout definitions are rejected.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    case_cfg["grid"]["da_processors_x"] = 4
    case_cfg["grid"]["programmatic_settings"]["da_processors_x"] = 2
    case_path = tmp_path / "case_conflicting_da_layout.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    result = run_picurv(
        [
            "validate",
            "--case",
            str(case_path),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ]
    )

    assert result.returncode == 1
    assert "conflicts with legacy grid.programmatic_settings.da_processors_x" in result.stderr


def test_validate_rejects_log_record_file_names(tmp_path):
    """!
    @brief The memory and per-step profiling records have fixed names; a `file` key is refused.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg.setdefault("diagnostics", {})["runtime_memory_log"] = {"enabled": True, "file": "Mem.log"}
    monitor_cfg.setdefault("profiling", {})["timestep_output"] = {"mode": "all", "file": "steps.csv"}
    monitor_path = tmp_path / "monitor_named_records.yml"
    picurv.write_yaml_file(str(monitor_path), monitor_cfg)

    result = run_picurv(
        [
            "validate",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(monitor_path),
        ]
    )

    assert result.returncode == 1
    assert "unsupported key at diagnostics.runtime_memory_log: 'file'" in result.stderr
    assert "unsupported key at profiling.timestep_output: 'file'" in result.stderr


def test_new_profiling_config_emits_explicit_timestep_flags(tmp_path):
    """!
    @brief Test that new profiling config emits explicit timestep flags.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg["profiling"] = {
        "timestep_output": {
            "mode": "selected",
            "functions": ["AdvanceSimulation"],
        },
        "final_summary": {"enabled": False},
        "helpers": ["UnpackSwarmFields", "MetricJacobian"],
    }

    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-profiling_timestep_mode selected" in content
    assert "-profiling_timestep_file" not in content  # the record name is fixed
    assert "-profiling_final_summary false" in content
    assert "-profiling_helpers UnpackSwarmFields,MetricJacobian" in content
    assert "-write_initial_checkpoint" not in content  # absent keys keep the defaults
    assert "-profile_config_file" in content


def test_boundary_checkpoint_switches_reach_the_control_file(tmp_path):
    """!
    @brief io.write_initial_checkpoint / write_final_checkpoint emit explicit boolean flags.
    @param[in] tmp_path Pytest temporary directory.
    @return None.
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg.setdefault("io", {}).update({"write_initial_checkpoint": False, "write_final_checkpoint": True})
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {"Case": str(valid / "case.yml"), "Solver": str(valid / "solver.yml"),
                    "Monitor": str(valid / "monitor.yml")}
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    content = Path(picurv.generate_solver_control_file(
        str(run_dir), "demo_run",
        {"case": case_cfg, "case_path": str(valid / "case.yml"), "solver": solver_cfg,
         "solver_path": str(valid / "solver.yml"), "monitor": monitor_cfg,
         "monitor_path": str(valid / "monitor.yml")},
        1, monitor_files)).read_text(encoding="utf-8")
    assert "-write_initial_checkpoint false" in content
    assert "-write_final_checkpoint true" in content


def test_profiling_helpers_resolve_names_or_all():
    """!
    @brief `profiling.helpers` enables named helper timers, or all of them, and nothing by default.
    @details A list is name-normalized; `all` passes through; anything else is refused. The
             control-file flag is checked with the other profiling flags.
    @return None.
    """
    picurv = load_picurv_module()
    assert picurv.resolve_profiling_config({})["helpers"] == []
    assert picurv.resolve_profiling_config({"profiling": {"helpers": "all"}})["helpers"] == ["all"]
    assert picurv.resolve_profiling_config(
        {"profiling": {"helpers": ["UnpackSwarmFields", "UnpackSwarmFields", "MetricJacobian"]}})["helpers"] == [
        "UnpackSwarmFields", "MetricJacobian"]
    for bad in ("some", 3, ["ok", ""], ["a,b"]):
        with pytest.raises(ValueError, match="profiling.helpers"):
            picurv.resolve_profiling_config({"profiling": {"helpers": bad}})



def test_diagnostics_config_emits_runtime_memory_flags_and_petsc_args(tmp_path):
    """!
    @brief Test structured diagnostics config emits C runtime flags and PETSc stage args.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg["diagnostics"] = {
        "petsc": {
            "info": {"enabled": True, "classes": ["snes", "ksp"]},
            "malloc_debug": True,
            "malloc_test": True,
            "log_view": True,
            "log_view_memory": True,
            "malloc_view_threshold": 128,
        },
        "runtime_memory_log": {
            "enabled": True,
        },
    }

    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-runtime_memory_log_enabled true" in content
    assert "-runtime_memory_log_file" not in content  # the record name is fixed
    assert "-malloc_debug" not in content

    args = picurv.build_petsc_diagnostics_args(monitor_cfg, str(run_dir), "Solver")
    assert "-malloc_debug" in args
    assert "-info" in args
    assert f"{run_dir / 'logs' / 'PETSc_Info_Solver.log'}:snes,ksp" in args
    assert "-malloc_test" in args
    assert "-log_view" in args
    assert "-log_view_memory" in args
    assert "-malloc_view_threshold" in args
    assert f":{run_dir / 'logs' / 'PETSc_LogView_Solver.log'}" in args


def test_structured_solver_monitoring_emits_prefixed_poisson_flags(tmp_path):
    """!
    @brief Test human-readable monitor solver settings emit prefixed Poisson control flags, and Newton-Krylov ones only under that solver.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg["solver_monitoring"] = {
        "momentum": {
            "newton_krylov_history": True,
            "snes_monitor": True,
            "snes_converged_reason": True,
            "ksp_monitor": True,
            "ksp_converged_reason": True,
        },
        "poisson": {
            "pic_true_residual": True,
            "true_residual": True,
            "converged_reason": True,
            "view": True,
        },
        "petsc_passthrough_options": {
            "-ps_pc_svd_monitor": True,
        },
    }

    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    nk_flags = ("-mom_nk_pic_monitor", "-mom_nk_snes_monitor", "-mom_nk_snes_converged_reason",
                "-mom_nk_ksp_monitor", "-mom_nk_ksp_converged_reason")
    # The fixture's momentum solver is Picard, which reads none of the Newton-Krylov monitors.
    assert not any(flag in content for flag in nk_flags)
    solver_cfg["strategy"]["momentum_solver"] = "Newton Krylov"
    solver_cfg.pop("momentum_solver", None)
    nk_content = Path(picurv.generate_solver_control_file(
        str(run_dir), "demo_run",
        {"case": case_cfg, "case_path": str(valid / "case.yml"), "solver": solver_cfg,
         "solver_path": str(valid / "solver.yml"), "monitor": monitor_cfg,
         "monitor_path": str(valid / "monitor.yml")},
        1, monitor_files)).read_text(encoding="utf-8")
    for flag in nk_flags:
        assert f"\n{flag}\n" in f"\n{nk_content}"
    assert "-mom_nk_ksp_converged_reason 1" not in nk_content
    assert "-ps_ksp_pic_monitor_true_residual" in content
    assert "-ps_ksp_monitor_true_residual" in content
    assert "-ps_ksp_converged_reason" in content
    assert "-ps_ksp_view" in content
    assert "-ps_pc_svd_monitor" in content
    # With a loaded Eulerian field neither solver runs, so none of their monitors is passed;
    # explicit PETSc passthrough options are the user's and are kept.
    solver_cfg.setdefault("operation_mode", {})["eulerian_field_source"] = "load"
    load_content = Path(picurv.generate_solver_control_file(
        str(run_dir), "demo_run",
        {"case": case_cfg, "case_path": str(valid / "case.yml"), "solver": solver_cfg,
         "solver_path": str(valid / "solver.yml"), "monitor": monitor_cfg,
         "monitor_path": str(valid / "monitor.yml")},
        1, monitor_files)).read_text(encoding="utf-8")
    for flag in (*nk_flags, "-ps_ksp_pic_monitor_true_residual", "-ps_ksp_monitor_true_residual",
                 "-ps_ksp_converged_reason", "-ps_ksp_view"):
        assert flag not in load_content
    assert "-ps_pc_svd_monitor" in load_content


def test_structured_solver_monitoring_false_emits_no_newton_switches():
    """! @brief False structured Newton monitor values emit no control switches. """
    picurv = load_picurv_module()
    keys = (
        "newton_krylov_history",
        "snes_monitor",
        "snes_converged_reason",
        "ksp_monitor",
        "ksp_converged_reason",
    )
    flags = picurv.resolve_solver_monitoring_flags(
        {"solver_monitoring": {"momentum": {key: False for key in keys}}}
    )
    control_lines = []

    picurv.append_passthrough_flags(control_lines, flags)

    assert control_lines == []


@pytest.mark.parametrize(
    "key",
    ["snes_monitor", "snes_converged_reason", "ksp_monitor", "ksp_converged_reason"],
)
def test_structured_solver_monitoring_rejects_invalid_newton_boolean(key):
    """!
    @brief Every structured Newton PETSc monitor accepts booleans only.
    @param[in] key Parametrized structured Newton monitor key.
    """
    picurv = load_picurv_module()
    with pytest.raises(ValueError, match=f"{key} must be boolean"):
        picurv.resolve_solver_monitoring_flags(
            {"solver_monitoring": {"momentum": {key: 1}}}
        )


def test_structured_solver_monitoring_rejects_invalid_newton_history_value():
    """! @brief Newton history monitoring accepts booleans only. """
    picurv = load_picurv_module()
    with pytest.raises(ValueError, match="newton_krylov_history must be boolean"):
        picurv.resolve_solver_monitoring_flags(
            {"solver_monitoring": {"momentum": {"newton_krylov_history": "yes"}}}
        )


def test_validate_rejects_bad_diagnostics_schema(tmp_path):
    """!
    @brief Test monitor diagnostics schema validation rejects bad value types.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    monitor_cfg["diagnostics"] = {
        "petsc": {"malloc_debug": "yes"},
    }
    monitor_path = tmp_path / "monitor_bad_diagnostics.yml"
    picurv.write_yaml_file(str(monitor_path), monitor_cfg)

    result = run_picurv(
        [
            "validate",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(monitor_path),
        ]
    )

    assert result.returncode == 1
    assert "monitor.diagnostics.petsc.malloc_debug" in result.stderr


def test_parse_runtime_memory_log_for_summary(tmp_path):
    """!
    @brief Test Runtime_Memory.log parser exposes latest memory signals.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    log_path = tmp_path / "Runtime_Memory.log"
    log_path.write_text(
        "# PICurv runtime memory log\n"
        "Step     Event      Process Current MB Max  Process Peak MB Max  PETSc Allocated MB Max  PETSc Peak Allocated MB Max  Process Change MB Max Reason\n"
        "1        Step                    10.000               12.000                 4.000                        5.000                  0.000 -\n"
        "2        Step                    15.000               16.000                 6.000                        7.000                  5.000 -\n"
        "2        Final                   15.000               16.000                 6.000                        7.000                  0.000 Complete\n",
        encoding="utf-8",
    )

    rows, order, meta = picurv._parse_runtime_memory_log(str(log_path))

    assert order == [1, 2]
    assert rows[2]["process_current_mb_max"] == pytest.approx(15.0)
    assert meta["latest_sample_row"]["step"] == 2
    assert meta["latest_sample_row"]["process_peak_mb_max"] == pytest.approx(16.0)
    assert meta["final_reason"] == "Complete"
    assert meta["max_process_change_mb"] == pytest.approx(5.0)


def test_restart_from_copies_checkpoint_and_sets_restart_dir(tmp_path):
    """!
    @brief Test that --restart-from copies checkpoint files and sets -restart_dir in control file.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    # Create a fake source run directory with checkpoint files at step 5
    source_run_dir = tmp_path / "old_run"
    (source_run_dir / "config").mkdir(parents=True)
    source_output = source_run_dir / "output"
    source_output.mkdir(parents=True)

    # Create fake checkpoint files for step 5
    write_eulerian_checkpoint(source_output, 5, include_particles=True)

    source_monitor_cfg = {
        "io": {
            "directories": {
                "output": "output",
                "restart": "restart",
            }
        }
    }
    picurv.write_yaml_file(str(source_run_dir / "config" / "monitor.yml"), source_monitor_cfg)

    case_cfg["run_control"]["start_step"] = 5
    case_path = tmp_path / "case_restart.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)

    # Simulate CLI args
    args = SimpleNamespace(restart_from=str(source_run_dir), continue_run=False, run_dir=None)
    new_run_dir = tmp_path / "new_run"
    new_run_dir.mkdir()

    resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(new_run_dir)
    )

    assert not is_continue
    assert resolved is not None
    # The committed bundle is materialized whole into the run's canonical restart input.
    bundle = Path(resolved) / "checkpoints" / "step_000000000005"
    assert (bundle / "eulerian" / "block_0000" / "Ucat.dat").exists()
    assert (bundle / "particles" / "position.dat").exists()

    # Verify control file uses the resolved path
    (new_run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(case_path),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(new_run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(new_run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(case_path),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
        restart_source_dir=resolved,
    )

    # The control file carries the run-relative canonical path, not an absolute one,
    # so a restored or relocated run stays valid without rewriting it.
    content = Path(control_file).read_text(encoding="utf-8")
    assert f"-restart_dir {picurv.CANONICAL_RUN_PATHS['restart']}" in content
    assert os.path.relpath(resolved, str(new_run_dir)) == picurv.CANONICAL_RUN_PATHS["restart"]


def test_restart_rejects_incomplete_eulerian_checkpoint_without_replacing_curated_data(tmp_path):
    """!
    @brief Reject incomplete restart data before replacing curated checkpoint content.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    case_cfg["run_control"]["start_step"] = 5

    source_run_dir = tmp_path / "old_run"
    source_output = source_run_dir / "output"
    source_output.mkdir(parents=True)
    write_eulerian_checkpoint(source_output, 5, fields=("Ucat",))
    (source_run_dir / "config").mkdir()
    picurv.write_yaml_file(
        str(source_run_dir / "config" / "monitor.yml"),
        {"io": {"directories": {"output": "output", "restart": "restart"}}},
    )
    new_run_dir = tmp_path / "new_run"
    curated = new_run_dir / "restart" / "sentinel"
    curated.mkdir(parents=True)
    (curated / "keep.txt").write_text("preserve", encoding="utf-8")
    args = SimpleNamespace(restart_from=str(source_run_dir), continue_run=False, run_dir=None)

    with pytest.raises(ValueError, match="missing required Eulerian field"):
        picurv.resolve_restart_source(args, case_cfg, solver_cfg, monitor_cfg, str(new_run_dir))
    assert (curated / "keep.txt").read_text(encoding="utf-8") == "preserve"


@pytest.mark.parametrize("cell_type_name", ["CellType", "Nvert"])
def test_checkpoint_inventory_accepts_the_cell_types_under_either_name(tmp_path, cell_type_name):
    """!
    @brief A checkpoint written before the rename of `Nvert` to `CellType` still validates.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] cell_type_name Name the checkpoint stores the cell types under.
    """
    picurv = load_picurv_module()
    write_eulerian_checkpoint(tmp_path, 5, fields=("Ucat", "Ucont", "Ucont_rm1", "P", cell_type_name))
    assert picurv._scan_committed_checkpoint_steps(str(tmp_path)) == {5}


def test_checkpoint_discovery_rejects_tampered_or_uncommitted_bundles(tmp_path):
    """!
    @brief Discovery accepts only manifest-hash-verified committed bundles.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    output = tmp_path / "output"
    valid_bundle = write_eulerian_checkpoint(output, 4)
    uncommitted = write_eulerian_checkpoint(output, 5)
    (uncommitted / "COMMITTED").unlink()
    tampered = write_eulerian_checkpoint(output, 6)
    with (tampered / "checkpoint.meta").open("a", encoding="utf-8") as stream:
        stream.write("-tampered true\n")

    assert picurv.detect_last_checkpoint_step(str(output)) == 4
    assert picurv.validate_committed_checkpoint(str(valid_bundle), 4)["bundle"] == str(valid_bundle)
    with pytest.raises(ValueError, match="committed checkpoint"):
        picurv.validate_committed_checkpoint(str(output), 5)
    with pytest.raises(ValueError, match="hash mismatch"):
        picurv.validate_committed_checkpoint(str(output), 6)


def test_restart_from_load_mode_materializes_the_consumed_sequence(tmp_path):
    """!
    @brief Test that --restart-from with eulerian "load" mode copies the whole sequence in.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    # Setup source run with all step files for "load" mode
    source_run_dir = tmp_path / "flow_run"
    (source_run_dir / "config").mkdir(parents=True)
    source_output = source_run_dir / "output"
    source_output.mkdir(parents=True)

    case_cfg["run_control"]["start_step"] = 0
    case_cfg["run_control"]["total_steps"] = 3
    solver_cfg.setdefault("operation_mode", {})
    solver_cfg["operation_mode"]["eulerian_field_source"] = "load"

    # Create step files 0-3
    for step in range(4):
        write_eulerian_checkpoint(source_output, step, "data")

    source_monitor_cfg = {"io": {"directories": {"output": "output"}}}
    picurv.write_yaml_file(str(source_run_dir / "config" / "monitor.yml"), source_monitor_cfg)

    args = SimpleNamespace(restart_from=str(source_run_dir), continue_run=False, run_dir=None)
    new_run_dir = tmp_path / "new_run"
    new_run_dir.mkdir()

    resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(new_run_dir)
    )

    assert not is_continue
    # Load mode materializes the whole consumed sequence into this run, so the new run
    # never depends on the source run remaining on local disk.
    assert resolved == str(new_run_dir / picurv.CANONICAL_RUN_PATHS["restart"])
    for step in range(4):
        bundle = Path(resolved) / "checkpoints" / f"step_{step:012d}"
        assert (bundle / "eulerian" / "block_0000" / "Ucat.dat").exists()


def test_restart_from_load_mode_missing_step_files_fails(tmp_path):
    """!
    @brief Test that load mode with missing step files raises error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    source_run_dir = tmp_path / "flow_run"
    (source_run_dir / "config").mkdir(parents=True)
    source_output = source_run_dir / "output"
    source_output.mkdir(parents=True)

    case_cfg["run_control"]["start_step"] = 0
    case_cfg["run_control"]["total_steps"] = 5
    solver_cfg.setdefault("operation_mode", {})
    solver_cfg["operation_mode"]["eulerian_field_source"] = "load"

    # Only create steps 0 and 1, missing 2-5
    write_eulerian_checkpoint(source_output, 0, "data")
    write_eulerian_checkpoint(source_output, 1, "data")

    source_monitor_cfg = {"io": {"directories": {"output": "output"}}}
    picurv.write_yaml_file(str(source_run_dir / "config" / "monitor.yml"), source_monitor_cfg)

    args = SimpleNamespace(restart_from=str(source_run_dir), continue_run=False, run_dir=None)

    with pytest.raises(ValueError, match="committed checkpoint.*missing"):
        picurv.resolve_restart_source(
            args, case_cfg, solver_cfg, monitor_cfg, str(tmp_path / "new_run")
        )


def test_continue_mode_auto_populates_restart(tmp_path):
    """!
    @brief Test that --continue auto-populates restart/ from output/ when restart/ is empty.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "my_run"
    output_dir = run_dir / "output"
    output_dir.mkdir(parents=True)
    (run_dir / "config").mkdir()

    case_cfg["run_control"]["start_step"] = 10
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), case_cfg)

    # Create checkpoint at step 10
    write_eulerian_checkpoint(output_dir, 10, "euler")

    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(run_dir)
    )

    assert is_continue
    assert resolved is not None
    # Continuation resolves to the same fixed restart-input home every other mode uses,
    # so the generated control carries one canonical path regardless of restart mode.
    assert resolved == str(run_dir / picurv.CANONICAL_RUN_PATHS["restart"])
    bundle = Path(resolved) / "checkpoints" / "step_000000000010"
    assert (bundle / "eulerian" / "block_0000" / "Ucat.dat").exists()


def _continuation_control(picurv, tmp_path, case_cfg, solver_cfg, monitor_cfg, args, run_dir):
    """!
    @brief Resolve a restart and generate its solver control file from the same case dictionary.
    @param[in] picurv Loaded CLI module.
    @param[in] tmp_path Pytest temporary directory.
    @param[in] case_cfg Case dictionary; restart resolution may update it in place.
    @param[in] solver_cfg Solver dictionary.
    @param[in] monitor_cfg Monitor dictionary.
    @param[in] args Restart arguments (restart_from / continue_run / run_dir).
    @param[in] run_dir Run directory receiving the restart input and control file.
    @return Text of the generated control file.
    """
    valid = FIXTURES / "valid"
    resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(run_dir)
    )
    case_path = tmp_path / "case_as_given.yml"
    picurv.write_yaml_file(str(case_path), case_cfg)
    source_files = {"Case": str(case_path), "Solver": str(valid / "solver.yml"),
                    "Monitor": str(valid / "monitor.yml")}
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir), "demo",
        {"case": case_cfg, "case_path": str(case_path), "solver": solver_cfg,
         "solver_path": str(valid / "solver.yml"), "monitor": monitor_cfg,
         "monitor_path": str(valid / "monitor.yml")},
        1, monitor_files, restart_source_dir=resolved, continue_mode=is_continue,
    )
    return Path(control_file).read_text(encoding="utf-8")


def _particle_restart_case(picurv, restart_mode):
    """!
    @brief Load the valid fixture as a particle restart at step 10.
    @param[in] picurv Loaded CLI module.
    @param[in] restart_mode Particle restart_mode to set, or None to leave it absent.
    @return Tuple of (case_cfg, solver_cfg, monitor_cfg).
    """
    valid = FIXTURES / "valid"
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    case_cfg["run_control"]["start_step"] = 10
    particles = case_cfg["models"]["physics"].setdefault("particles", {})
    particles.pop("restart_mode", None)
    if restart_mode is not None:
        particles["restart_mode"] = restart_mode
    return case_cfg, solver_cfg, monitor_cfg


@pytest.mark.parametrize("restart_mode", ["init", None])
def test_run_continue_loads_the_particles_a_checkpoint_holds(tmp_path, restart_mode, capsys):
    """!
    @brief `run --continue` from a particle checkpoint restores the particles, whatever the case file says.

    A case file reused from a branched restart still says restart_mode 'init'; passed through, the
    solver seeds a new population over the checkpoint's (FINDING 2026-11-15, thread
    dev_continue-particle-load). Both an explicit 'init' and an absent mode must reach the control
    file as 'load'. Fails if resolve_restart_source stops calling load_particles_on_continuation.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] restart_mode Particle restart_mode in the case file (None: absent).
    @param[in] capsys Pytest output-capture fixture.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg = _particle_restart_case(picurv, restart_mode)
    run_dir = tmp_path / "my_run"
    (run_dir / "config").mkdir(parents=True)
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), case_cfg)
    write_eulerian_checkpoint(run_dir / "output", 10, "euler", include_particles=True)
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    control = _continuation_control(picurv, tmp_path, case_cfg, solver_cfg, monitor_cfg, args, run_dir)

    assert '-particle_restart_mode "load"' in control
    assert "setting particle restart_mode='load'" in capsys.readouterr().err
    staged = run_dir / picurv.CANONICAL_RUN_PATHS["restart"] / "checkpoints" / "step_000000000010"
    assert (staged / "particles" / "position.dat").is_file()


def test_run_continue_keeps_init_on_a_flow_only_checkpoint(tmp_path):
    """!
    @brief Control: continuing a flow-only checkpoint keeps 'init', so particles can still be introduced in place.
    @details Fails if the continuation rule switched to 'load' without checking that the checkpoint holds particles.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg = _particle_restart_case(picurv, "init")
    run_dir = tmp_path / "my_run"
    (run_dir / "config").mkdir(parents=True)
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), case_cfg)
    write_eulerian_checkpoint(run_dir / "output", 10, "euler")
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    control = _continuation_control(picurv, tmp_path, case_cfg, solver_cfg, monitor_cfg, args, run_dir)

    assert '-particle_restart_mode "init"' in control


def test_restart_from_keeps_init_on_a_particle_checkpoint(tmp_path):
    """!
    @brief Control: a branched restart with 'init' still seeds a new population into a particle checkpoint's flow.
    @details Fails if the continuation rule leaked into the --restart-from branch.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg = _particle_restart_case(picurv, "init")
    source_run = tmp_path / "source_run"
    (source_run / "config").mkdir(parents=True)
    picurv.write_yaml_file(str(source_run / "config" / "monitor.yml"), monitor_cfg)
    write_eulerian_checkpoint(source_run / "output", 10, "euler", include_particles=True)
    new_run = tmp_path / "new_run"
    (new_run / "config").mkdir(parents=True)
    args = SimpleNamespace(restart_from=str(source_run), continue_run=False, run_dir=None,
                           statistics_state="reset")

    control = _continuation_control(picurv, tmp_path, case_cfg, solver_cfg, monitor_cfg, args, new_run)

    assert '-particle_restart_mode "init"' in control


def test_load_particles_on_continuation_refuses_a_damaged_particle_bundle(tmp_path):
    """!
    @brief A damaged checkpoint raises instead of reading as "no particles", which would re-seed silently.
    @details Fails if load_particles_on_continuation swallows the validation error (as the sweep path once did).
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()
    case_cfg, _solver_cfg, _monitor_cfg = _particle_restart_case(picurv, "init")
    bundle = write_eulerian_checkpoint(tmp_path / "output", 10, "euler", include_particles=True)
    (bundle / "particles" / "position.dat").write_text("x", encoding="utf-8")   # truncated

    with pytest.raises(ValueError, match="missing or truncated"):
        picurv.load_particles_on_continuation(case_cfg, str(tmp_path / "output"), 10)
    assert case_cfg["models"]["physics"]["particles"]["restart_mode"] == "init"
    assert picurv.load_particles_on_continuation(case_cfg, str(tmp_path / "output"), 20) is False


def test_continue_refuses_to_start_before_the_last_committed_checkpoint(tmp_path):
    """!
    @brief Test that an in-place continuation cannot rewind a run.

    The solver never overwrites a committed checkpoint, so continuing from an earlier one
    would keep the later states of the old trajectory. The refusal names both the step to
    extend from and the branch alternative.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    run_dir = tmp_path / "my_run"
    output_dir = run_dir / "output"
    output_dir.mkdir(parents=True)
    (run_dir / "config").mkdir()
    case_cfg["run_control"]["start_step"] = 10
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), case_cfg)
    write_eulerian_checkpoint(output_dir, 10, "euler")
    write_eulerian_checkpoint(output_dir, 20, "euler")
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    with pytest.raises(ValueError, match=r"through step 20.*start_step to 20.*--restart-from"):
        picurv.resolve_restart_source(args, case_cfg, solver_cfg, monitor_cfg, str(run_dir))

    case_cfg["run_control"]["start_step"] = 20
    _resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(run_dir)
    )
    assert is_continue


def test_continue_mode_ignores_uncommitted_restart_staging(tmp_path):
    """!
    @brief Test that --continue uses curated restart/ over output/ (warm-up-and-discard).
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "my_run"

    # A committed output bundle is authoritative for in-place continuation.
    (run_dir / "output").mkdir(parents=True)
    output_bundle = write_eulerian_checkpoint(run_dir / "output", 10, "output_version")
    (run_dir / "restart").mkdir(parents=True)
    (run_dir / "restart" / "stale.dat").write_text("uncommitted", encoding="utf-8")

    case_cfg["run_control"]["start_step"] = 10
    (run_dir / "config").mkdir()
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), case_cfg)

    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    resolved, is_continue, _lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(run_dir)
    )

    assert is_continue
    assert resolved == str(run_dir / picurv.CANONICAL_RUN_PATHS["restart"])
    # The committed output bundle is the source; the uncommitted staging file is not
    # consulted and is never promoted into the restart input.
    materialized = Path(resolved) / "checkpoints" / "step_000000000010"
    assert (materialized / "eulerian" / "block_0000" / "Ucat.dat").read_text(
        encoding="utf-8"
    ) == (Path(output_bundle) / "eulerian" / "block_0000" / "Ucat.dat").read_text(encoding="utf-8")
    assert not (materialized / "stale.dat").exists()


def test_continue_rejects_physical_case_change(tmp_path):
    """!
    @brief In-place continuation allows time controls but rejects physical-case changes.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    saved_case = picurv.read_yaml_file(str(valid / "case.yml"))
    requested_case = json.loads(json.dumps(saved_case))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    run_dir = tmp_path / "same_run"
    (run_dir / "config").mkdir(parents=True)
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), saved_case)
    write_eulerian_checkpoint(run_dir / "output", 10)

    requested_case["run_control"]["start_step"] = 10
    requested_case["run_control"]["total_steps"] = 20
    requested_case["properties"]["fluid"]["viscosity"] = 999.0
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    with pytest.raises(ValueError, match="cannot change the physical case"):
        picurv.resolve_restart_source(
            args, requested_case, solver_cfg, monitor_cfg, str(run_dir)
        )


def test_continue_accepts_a_changed_domain_decomposition(tmp_path):
    """!
    @brief The MPI layout is not physics: a run may continue on a different decomposition.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    saved_case = picurv.read_yaml_file(str(valid / "case.yml"))
    saved_case["grid"].update(da_processors_x=1, da_processors_y=1, da_processors_z=2)
    requested_case = json.loads(json.dumps(saved_case))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))
    run_dir = tmp_path / "same_run"
    (run_dir / "config").mkdir(parents=True)
    picurv.write_yaml_file(str(run_dir / "config" / "case.yml"), saved_case)
    write_eulerian_checkpoint(run_dir / "output", 10)

    requested_case["run_control"]["start_step"] = 10
    requested_case["grid"].update(da_processors_x=2, da_processors_y=2, da_processors_z=1)
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    _, continue_mode, _ = picurv.resolve_restart_source(
        args, requested_case, solver_cfg, monitor_cfg, str(run_dir), materialize=False
    )
    assert continue_mode


def test_da_layout_check_matches_the_coarsest_multigrid_widths():
    """!
    @brief The layout check reproduces grid setup's stencil-width abort, and nothing more.
    @details The duct's 129 x 129 x 257 nodes coarsen to 10 x 10 x 18 DMDA points at five
             levels and 18 x 18 x 34 at four. With a periodic face the stencil is 3 on every
             axis, so 4 x 4 x 3 fails at five levels and passes at four, and 8 ranks on an
             18-point axis fail - the three outcomes measured on the cluster.
    @return None.
    """
    picurv = load_picurv_module()
    dims = [(129, 129, 257)]

    def problems(layout, levels, periodic=True):
        """!
        @brief Run the layout check for one rank layout on the duct grid.
        @param[in] layout Ranks per axis.
        @param[in] levels Multigrid levels.
        @param[in] periodic Whether a face is PERIODIC.
        @return The check's problem messages.
        """
        grid = dict(zip(("da_processors_x", "da_processors_y", "da_processors_z"), layout))
        solver = {"poisson_solver": {"multigrid": {"levels": levels}}}
        return picurv.da_processor_layout_problems(
            grid, layout[0] * layout[1] * layout[2], dims, solver, periodic)

    five = problems((4, 4, 3), 5)
    assert len(five) == 2 and all("stencil width 3" in p for p in five)
    assert problems((4, 4, 3), 4) == []
    assert problems((4, 4, 6), 4) == []
    assert any("da_processors_x = 8" in p for p in problems((8, 4, 6), 4))
    # Without a periodic face the stencil is 2, and 4 ranks fit on 10 points.
    assert problems((4, 4, 3), 5, periodic=False) == []
    # Semi-coarsening an axis keeps its full width at every level.
    semi = {"poisson_solver": {"multigrid": {"levels": 5, "semi_coarsening": {"i": True, "j": True}}}}
    grid = {"da_processors_x": 4, "da_processors_y": 4, "da_processors_z": 3}
    assert picurv.da_processor_layout_problems(grid, 48, dims, semi, True) == []


_UNCOARSENED_I = {"poisson_solver": {"multigrid": {"levels": 3, "semi_coarsening": {"i": True}}}}


def test_wall_model_layout_check_refuses_a_rank_short_of_the_reference_cell():
    """!
    @brief With the wall model on, a rank needs 3 finest-level points normal to a modelled wall.
    @details `ApplyWallFunction()` reads the cell two nodes from the wall out of the owning
             rank's block, and stops the run when that rank owns fewer than 3 points. Five
             i nodes give 6 DMDA points, so 3 ranks on i get 2 each: enough for the
             non-periodic stencil width 2, short of the wall model's 3. The class is any
             axis the stencil check leaves at 2 points per rank - one multigrid level, or a
             semi-coarsened axis - that carries a modelled wall; a coarsened axis already
             gets at least 3. Controls: the wall model off, and the walls on other axes.
    @return None.
    """
    picurv = load_picurv_module()
    dims = [(5, 33, 33)]
    grid = {"da_processors_x": 3, "da_processors_y": 1, "da_processors_z": 1}
    one_level = {"poisson_solver": {"multigrid": {"levels": 1}}}
    for solver in (one_level, _UNCOARSENED_I):
        refused = picurv.da_processor_layout_problems(grid, 3, dims, solver, False, wall_axes=[{0}])
        assert len(refused) == 1
        assert "grid.da_processors_x = 3 is too many ranks for block 0's i axis with the wall model on" in refused[0]
        assert "a rank gets 2, below the 3" in refused[0] and "at most 2 rank(s)" in refused[0]
        assert picurv.da_processor_layout_problems(grid, 3, dims, solver, False) == []
        assert picurv.da_processor_layout_problems(grid, 3, dims, solver, False, wall_axes=[{1, 2}]) == []
    # Two ranks give 3 points each, which the wall model accepts.
    two = {"da_processors_x": 2, "da_processors_y": 1, "da_processors_z": 1}
    assert picurv.da_processor_layout_problems(two, 2, dims, one_level, False, wall_axes=[{0}]) == []
    # A second block's walls apply to that block only.
    assert picurv.da_processor_layout_problems(grid, 3, dims * 2, one_level, False,
                                               wall_axes=[set(), {0}])[0].startswith(
        "grid.da_processors_x = 3 is too many ranks for block 1's i axis")


def test_wall_modelled_axes_are_the_faces_the_wall_model_visits():
    """!
    @brief The axes checked are those with a WALL face whose handler is not free_slip, with the model on.
    @details Mirrors `BoundaryFaceHasWallShear()` and the `-wallfunction` flag, whose
             `enabled` defaults to true. The fixture has no-slip walls on i and j and an
             inlet and outlet on k.
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    assert picurv.case_wall_modelled_axes(case_cfg) is None
    turbulence = case_cfg["models"]["physics"].setdefault("turbulence", {})
    turbulence["wall_function"] = {"model": "log_law"}
    assert picurv.case_wall_modelled_axes(case_cfg) == [{0, 1}]
    turbulence["wall_function"]["enabled"] = False
    assert picurv.case_wall_modelled_axes(case_cfg) is None
    turbulence["wall_function"]["enabled"] = True
    # One modelled wall is enough to constrain its axis; two free-slip walls do not.
    case_cfg["boundary_conditions"][1]["handler"] = "free_slip"
    assert picurv.case_wall_modelled_axes(case_cfg) == [{0, 1}]
    case_cfg["boundary_conditions"][0]["handler"] = "free_slip"
    assert picurv.case_wall_modelled_axes(case_cfg) == [{1}]


def test_wall_model_pairing_counts_an_omitted_enabled_as_on():
    """!
    @brief The wall-model pairing checks run whenever the launcher would turn the model on.
    @details A `wall_function` block without `enabled` writes `-wallfunction` on, so the
             missing-LES and laminar refusals must apply to it as they do to `enabled: true`.
             `enabled: false` is the control. A non-boolean is left to the flag's own check.
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    assert picurv._case_reynolds_number(case_cfg) < 1000.0
    for wall_cfg, refusals in (({"model": "log_law"}, 2), ({"model": "log_law", "enabled": True}, 2),
                               ({"model": "log_law", "enabled": False}, 0),
                               ({"model": "log_law", "enabled": "yes"}, 0)):
        errors = []
        picurv.validate_wall_model_pairing(case_cfg, None, wall_cfg, "case.yml", errors, [])
        assert len(errors) == refusals, (wall_cfg, errors)


def test_auto_decomposition_skips_layouts_the_wall_model_refuses():
    """!
    @brief choose_decomposition passes over a split that leaves a rank 2 points normal to a modelled wall.
    @details On 7 x 6 x 4 nodes at one multigrid level, 3 ranks on i (8 points, 2 each)
             cut the least area and win without the wall model. With a modelled wall on
             i they are skipped for 3 ranks on j; with the walls on j only, i still wins.
             When no layout fits, the refusal names the wall model's requirement.
    @return None.
    """
    picurv = load_picurv_module()
    dims = [(7, 6, 4)]
    solver = {"poisson_solver": {"multigrid": {"levels": 1}}}
    assert picurv.choose_decomposition(3, dims, solver, False) == (3, 1, 1)
    assert picurv.choose_decomposition(3, dims, solver, False, [{0}]) == (1, 3, 1)
    assert picurv.choose_decomposition(3, dims, solver, False, [{1}]) == (3, 1, 1)
    assert picurv.resolve_decomposition(3, {}, dims, solver, False, wall_axes=[{0}])["layout"] == (1, 3, 1)
    refused = picurv.resolve_decomposition(3, {}, dims, solver, False, wall_axes=[{0, 1}])
    assert refused["layout"] is None
    assert "3 on the finest level normal to a modelled wall" in refused["problems"][0]
    given = picurv.resolve_decomposition(3, {}, dims, solver, False, (3, 1, 1), wall_axes=[{0}])
    assert given["problems"][0].startswith("--ni = 3 is too many ranks for block 0's i axis with the wall model on")


def _write_wall_modelled_case(directory: Path, enabled: bool) -> tuple:
    """!
    @brief Write the fixture case with LES and a log-law wall model, and a solver leaving i uncoarsened.
    @details The fixture's 9 i nodes give 10 points; with i semi-coarsened, 4 ranks on i get
             2 each at every level, which grid setup accepts and `ApplyWallFunction()` refuses.
             The density gives Reynolds number 2000, above the wall model's laminar refusal.
    @param[in] directory Directory to write case.yml and solver.yml into.
    @param[in] enabled `wall_function.enabled`.
    @return (case path, solver path).
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    solver_cfg["poisson_solver"]["multigrid"]["semi_coarsening"]["i"] = True
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    case_cfg["properties"]["fluid"]["density"] = 2000.0
    case_cfg["models"]["physics"]["turbulence"] = {
        "les": {"model": "constant_smagorinsky"},
        "wall_function": {"enabled": enabled, "model": "log_law"}}
    directory.mkdir(parents=True, exist_ok=True)
    picurv.write_yaml_file(str(directory / "case.yml"), case_cfg)
    picurv.write_yaml_file(str(directory / "solver.yml"), solver_cfg)
    return directory / "case.yml", directory / "solver.yml"


def test_validate_refuses_a_rank_layout_the_wall_model_cannot_use(tmp_path):
    """!
    @brief validate refuses 4 ranks on an uncoarsened 10-point i axis with the wall model on, and accepts them off.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    outcomes = {}
    for enabled in (True, False):
        case_path, solver_path = _write_wall_modelled_case(tmp_path / str(enabled), enabled)
        case_cfg = picurv.read_yaml_file(str(case_path))
        case_cfg["grid"]["da_processors_x"] = 4
        picurv.write_yaml_file(str(case_path), case_cfg)
        outcomes[enabled] = run_picurv(["validate", "--case", str(case_path), "--solver", str(solver_path),
                                        "--monitor", str(FIXTURES / "valid" / "monitor.yml")])
    refused = outcomes[True]
    assert refused.returncode != 0
    assert "grid.da_processors_x = 4 is too many ranks for block 0's i axis with the wall model on" in (
        refused.stdout + refused.stderr)
    assert outcomes[False].returncode == 0, outcomes[False].stdout + outcomes[False].stderr


def test_run_plan_and_staging_refuse_a_layout_the_wall_model_cannot_use(tmp_path):
    """!
    @brief `run --dry-run` blocks the solve's layout and a real run is refused at staging; the post layout is not checked.
    @details The postprocessor never applies the wall model, so the same layout is no
             problem for it. The real run leaves no run directory behind.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    workspace = make_workspace(tmp_path)
    case_path, solver_path = _write_wall_modelled_case(workspace / "cfg", True)
    valid = FIXTURES / "valid"
    base = ["run", "--solve", "--case", str(case_path), "--solver", str(solver_path),
            "--monitor", str(valid / "monitor.yml"), "--ni", "4", "--nj", "1", "--nk", "1"]
    message = "--ni = 4 is too many ranks for block 0's i axis with the wall model on"
    plan = run_picurv(base + ["--post-process", "--post", str(valid / "post.yml"), "--dry-run", "--format", "json"],
                      cwd=workspace)
    assert plan.returncode != 0
    payload = json.loads(plan.stdout)
    assert [problem for problem in payload["blocking"] if message in problem]
    assert payload["post_decomposition"]["layout"] == [4, 1, 1]
    refused = run_picurv(base, cwd=workspace)
    assert refused.returncode == 1
    assert "Traceback" not in refused.stderr
    assert message in refused.stderr
    assert not list((workspace / "runs").glob("*"))
    _write_wall_modelled_case(workspace / "cfg", False)
    accepted = run_picurv(base + ["--dry-run", "--format", "json"], cwd=workspace)
    assert accepted.returncode == 0, accepted.stdout + accepted.stderr


def test_grid_gen_dimensions_resolve_without_building_the_grid(tmp_path):
    """!
    @brief A grid.gen case's node counts come from grid.gen's own parameter precedence.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_path = tmp_path / "case.yml"
    case_cfg = {"grid": {"mode": "grid_gen", "generator": {
        "config_file": str(REPO_ROOT / "config" / "grids" / "square_duct_reb4410.cfg"),
        "grid_type": "box", "cli_args": ["--ncells-k", "128"]}}}
    assert picurv.resolve_grid_node_dims(case_cfg, str(case_path)) == [(129, 129, 129)]
    assert not list(tmp_path.iterdir())


def test_continue_mode_sets_continue_mode_flag(tmp_path):
    """!
    @brief Test that --continue produces -continue_mode true in control file.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "my_run"
    (run_dir / "config").mkdir(parents=True)

    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
        },
        1,
        monitor_files,
        continue_mode=True,
    )

    content = Path(control_file).read_text(encoding="utf-8")
    assert "-continue_mode true" in content


@pytest.mark.parametrize("continue_mode, statistics_state, expected", [
    (True, None, None),
    (True, "carry", None),
    (True, "reset", "-field_statistics_continue false"),
    (False, None, None),
    (False, "reset", None),
    (False, "carry", "-field_statistics_continue true"),
])
def test_statistics_state_reaches_the_solver_on_continue_and_branch(tmp_path, continue_mode,
                                                                     statistics_state, expected):
    """!
    @brief Test that --statistics-state is honoured by --continue as well as by a branch.
    @details A continuation carries its windows unless reset is asked for, so only an explicit
             reset emits `-field_statistics_continue false` after `-continue_mode true` (the
             solver lets that option override the continue default). A branch resets unless
             carry is asked for. Without the reset flag on continue, `--statistics-state reset`
             would be accepted and silently ignored.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] continue_mode Whether the control file is for an in-place continuation.
    @param[in] statistics_state Value of --statistics-state, or None when it was not given.
    @param[in] expected The `-field_statistics_continue` line expected, or None for none.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "my_run"
    (run_dir / "config").mkdir(parents=True)
    source_files = {
        "Case": str(valid / "case.yml"),
        "Solver": str(valid / "solver.yml"),
        "Monitor": str(valid / "monitor.yml"),
    }
    monitor_files = picurv.prepare_monitor_files(str(run_dir), "demo_run", monitor_cfg, source_files)
    control_file = picurv.generate_solver_control_file(
        str(run_dir),
        "demo_run",
        {
            "case": case_cfg,
            "case_path": str(valid / "case.yml"),
            "solver": solver_cfg,
            "solver_path": str(valid / "solver.yml"),
            "monitor": monitor_cfg,
            "monitor_path": str(valid / "monitor.yml"),
            "statistics_state": statistics_state,
        },
        1,
        monitor_files,
        continue_mode=continue_mode,
    )

    lines = Path(control_file).read_text(encoding="utf-8").splitlines()
    emitted = [line for line in lines if line.startswith("-field_statistics_continue")]
    assert emitted == ([expected] if expected else [])
    if continue_mode:
        assert lines.index("-continue_mode true") < (lines.index(expected) if expected else len(lines))


def test_restart_from_and_continue_mutually_exclusive(tmp_path):
    """!
    @brief Test that --restart-from and --continue together raise an error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["run_control"]["start_step"] = 5

    args = SimpleNamespace(restart_from="/some/dir", continue_run=True, run_dir="/some/dir")

    with pytest.raises(ValueError, match="mutually exclusive"):
        picurv.resolve_restart_source(args, case_cfg, solver_cfg, monitor_cfg, str(tmp_path))


def test_continue_without_run_dir_fails(tmp_path):
    """!
    @brief Test that --continue without --run-dir raises an error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["run_control"]["start_step"] = 5

    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=None)

    with pytest.raises(ValueError) as exc_info:
        picurv.resolve_restart_source(args, case_cfg, solver_cfg, monitor_cfg, str(tmp_path))

    message = str(exc_info.value)
    assert "--continue --run-dir <run_dir>" in message
    assert "--restart-from <run_dir>" in message


@pytest.mark.parametrize("dry_run", [False, True])
def test_continue_without_run_dir_cli_error_lists_both_restart_forms(tmp_path, dry_run):
    """!
    @brief Test that the CLI explains both ways to supply a restart run directory.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] dry_run Whether to exercise dry-run planning or normal execution.
    """
    valid = FIXTURES / "valid"
    args = [
        "run",
        "--solve",
        "--continue",
        "--case",
        str(valid / "case.yml"),
        "--solver",
        str(valid / "solver.yml"),
        "--monitor",
        str(valid / "monitor.yml"),
    ]
    if dry_run:
        args.append("--dry-run")

    result = run_picurv(args, cwd=tmp_path)

    assert result.returncode == 2
    assert "--continue --run-dir <run_dir>" in result.stderr
    assert "--restart-from <run_dir>" in result.stderr


def test_continue_with_zero_start_step_fails(tmp_path):
    """!
    @brief Test that solver --continue rejects a fresh-start timestep.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    run_dir = tmp_path / "my_run"
    run_dir.mkdir()
    case_cfg["run_control"]["start_step"] = 0
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(run_dir))

    with pytest.raises(ValueError, match=r"start_step > 0.*fresh start"):
        picurv.resolve_restart_source(
            args, case_cfg, solver_cfg, monitor_cfg, str(run_dir)
        )


def test_wall_function_roughness_is_rejected_for_models_without_one(tmp_path):
    """!
    @brief Test roughness_height is refused for wall models that have no roughness term.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    valid = FIXTURES / "valid"

    for model in ("werner", "cabot"):
        case_dir = tmp_path / model
        case_dir.mkdir()
        for name in ("case.yml", "solver.yml", "monitor.yml", "post.yml"):
            shutil.copy(valid / name, case_dir / name)
        case_cfg = picurv.read_yaml_file(str(case_dir / "case.yml"))
        turbulence = (case_cfg.setdefault("models", {}).setdefault("physics", {})
                              .setdefault("turbulence", {}))
        # Werner-Wengle has no roughness formulation and Cabot discards the argument, so
        # a roughness set here would be silently dropped rather than applied.
        turbulence["wall_function"] = {
            "enabled": True, "model": model, "roughness_height": 1.0e-4,
        }
        picurv.write_yaml_file(str(case_dir / "case.yml"), case_cfg)

        result = run_picurv(
            ["validate", "--case", str(case_dir / "case.yml"),
             "--solver", str(case_dir / "solver.yml"),
             "--monitor", str(case_dir / "monitor.yml"),
             "--post", str(case_dir / "post.yml")],
            cwd=tmp_path)
        assert result.returncode != 0, model
        assert "roughness_height" in result.stderr + result.stdout, model
        assert "log_law" in result.stderr + result.stdout, model


def test_needs_restart_source_analytical_init_no_source(tmp_path):
    """!
    @brief Test that analytical + init + start_step > 0 does not need restart source (F3).
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))

    case_cfg["run_control"]["start_step"] = 10
    solver_cfg.setdefault("operation_mode", {})
    solver_cfg["operation_mode"]["eulerian_field_source"] = "analytical"
    # Ensure particle restart mode is init (not load)
    case_cfg.setdefault("models", {}).setdefault("physics", {}).setdefault("particles", {})
    case_cfg["models"]["physics"]["particles"]["restart_mode"] = "init"

    assert not picurv.needs_restart_source(case_cfg, solver_cfg)


def test_needs_restart_source_required_when_load_mode():
    """!
    @brief Test that needs_restart_source is True when eulerian is "load".
    """
    picurv = load_picurv_module()
    case_cfg = {"run_control": {"start_step": 0}}
    solver_cfg = {"operation_mode": {"eulerian_field_source": "load"}}
    assert picurv.needs_restart_source(case_cfg, solver_cfg)


def test_needs_restart_source_no_flags_start_step_zero():
    """!
    @brief Test that needs_restart_source is False for standard fresh run.
    """
    picurv = load_picurv_module()
    case_cfg = {"run_control": {"start_step": 0}}
    solver_cfg = {"operation_mode": {"eulerian_field_source": "solve"}}
    assert not picurv.needs_restart_source(case_cfg, solver_cfg)


def test_no_restart_flags_with_restart_needed_fails(tmp_path):
    """!
    @brief Test that start_step > 0 without --restart-from or --continue raises error (F5).
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    case_cfg["run_control"]["start_step"] = 5

    args = SimpleNamespace(restart_from=None, continue_run=False, run_dir=None)

    with pytest.raises(ValueError, match="Restart data required"):
        picurv.resolve_restart_source(args, case_cfg, solver_cfg, monitor_cfg, str(tmp_path))


def test_dry_run_local_solver_and_post_proc_counts():
    """!
    @brief Test that dry run uses the requested rank count for solver and post-processing.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--num-procs",
            "8",
            "--dry-run",
            "--format",
            "json",
        ]
    )
    assert result.returncode == 0
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["num_procs_effective"] == 8
    assert payload["stages"]["post-process"]["num_procs_effective"] == 8
    assert "mpiexec" in payload["stages"]["solve"]["launch_command_string"]
    assert "-n 8" in payload["stages"]["solve"]["launch_command_string"]
    assert "mpiexec" in payload["stages"]["post-process"]["launch_command_string"]
    assert "-n 8" in payload["stages"]["post-process"]["launch_command_string"]


def test_dry_run_local_accepts_launcher_override_for_login_node_runs():
    """!
    @brief Test that local multi-rank dry-run honors launcher override env vars.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--num-procs",
            "4",
            "--dry-run",
            "--format",
            "json",
        ],
        env={"PICURV_MPI_LAUNCHER": "mpirun -mca pml ucx -mca btl '^uct,ofi' -mca mtl '^ofi'"},
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    launch_command = payload["stages"]["solve"]["launch_command"]
    assert launch_command[0] == "mpirun"
    assert launch_command[1:10] == ["-mca", "pml", "ucx", "-mca", "btl", "^uct,ofi", "-mca", "mtl", "^ofi"]
    assert launch_command[10:12] == ["-n", "4"]


def test_dry_run_local_reads_shared_runtime_execution_config(tmp_path):
    """!
    @brief Test that local multi-rank dry-run can read .picurv-execution.yml.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-execution.yml").write_text(
        "\n".join(
            [
                "default_execution:",
                "  launcher: \"mpirun\"",
                "  launcher_args:",
                "    - -mca",
                "    - pml",
                "    - ucx",
                "    - -mca",
                "    - btl",
                "    - ^uct,ofi",
                "    - -mca",
                "    - mtl",
                "    - ^ofi",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--num-procs",
            "4",
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    launch_command = payload["stages"]["solve"]["launch_command"]
    assert launch_command[0] == "mpirun"
    assert launch_command[1:10] == ["-mca", "pml", "ucx", "-mca", "btl", "^uct,ofi", "-mca", "mtl", "^ofi"]
    assert launch_command[10:12] == ["-n", "4"]


def test_env_launcher_override_wins_over_shared_runtime_execution_config(tmp_path):
    """!
    @brief Test that env launcher override takes precedence over .picurv-execution.yml.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-execution.yml").write_text(
        "\n".join(
            [
                "default_execution:",
                "  launcher: \"mpiexec\"",
                "  launcher_args:",
                "    - --from-config",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--num-procs",
            "3",
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
        env={"PICURV_MPI_LAUNCHER": "mpirun --from-env"},
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    launch_command = payload["stages"]["solve"]["launch_command"]
    assert launch_command[:4] == ["mpirun", "--from-env", "-n", "3"]


def test_dry_run_local_still_reads_legacy_local_runtime_config(tmp_path):
    """!
    @brief Test that legacy .picurv-local.yml remains supported for local runs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-local.yml").write_text(
        "\n".join(
            [
                "local_execution:",
                "  launcher: \"mpirun\"",
                "  launcher_args:",
                "    - --legacy-local",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--num-procs",
            "3",
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][:4] == ["mpirun", "--legacy-local", "-n", "3"]


def test_dry_run_cluster_post_uses_cluster_tasks(tmp_path):
    """!
    @brief Test that dry run uses the cluster task count for solver and post-processing.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    cluster_override = tmp_path / "cluster_tmp_ntasks4.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher: \"srun\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--cluster",
            str(cluster_override),
            "--num-procs",
            "4",
            "--dry-run",
            "--format",
            "json",
        ]
    )
    assert result.returncode == 0
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["num_procs_effective"] == 4
    assert payload["stages"]["post-process"]["num_procs_effective"] == 4
    assert "-n 4" in payload["stages"]["solve"]["launch_command_string"]
    assert "-n 4" in payload["stages"]["post-process"]["launch_command_string"]


def test_dry_run_cluster_accepts_inline_launcher_tokens(tmp_path):
    """!
    @brief Test that cluster dry-run accepts launcher strings with inline site flags.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    cluster_override = tmp_path / "cluster_inline_launcher.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher: \"mpirun -mca pml ucx -mca btl '^uct,ofi' -mca mtl '^ofi'\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--cluster",
            str(cluster_override),
            "--dry-run",
            "--format",
            "json",
        ]
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    launch_command = payload["stages"]["solve"]["launch_command"]
    assert launch_command[0] == "mpirun"
    assert launch_command[1:10] == ["-mca", "pml", "ucx", "-mca", "btl", "^uct,ofi", "-mca", "mtl", "^ofi"]
    assert launch_command[10:12] == ["-np", "4"]


def test_dry_run_cluster_reads_shared_runtime_execution_config(tmp_path):
    """!
    @brief Test that cluster dry-run falls back to .picurv-execution.yml when cluster.yml omits launcher tokens.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-execution.yml").write_text(
        "\n".join(
            [
                "default_execution:",
                "  launcher: \"mpirun\"",
                "  launcher_args:",
                "    - --from-shared-site",
                "",
            ]
        ),
        encoding="utf-8",
    )
    cluster_override = tmp_path / "cluster_shared_launcher.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--cluster",
            str(cluster_override),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][:4] == ["mpirun", "--from-shared-site", "-np", "4"]


def test_cluster_yml_launcher_args_override_shared_cluster_execution(tmp_path):
    """!
    @brief Test that cluster.yml launcher_args can override shared cluster defaults without redefining launcher.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-execution.yml").write_text(
        "\n".join(
            [
                "default_execution:",
                "  launcher: \"mpiexec\"",
                "  launcher_args:",
                "    - --default-shared",
                "",
                "cluster_execution:",
                "  launcher: \"mpirun\"",
                "  launcher_args:",
                "    - --cluster-shared",
                "",
            ]
        ),
        encoding="utf-8",
    )
    cluster_override = tmp_path / "cluster_override_launcher_args.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher_args:",
                "    - --cluster-explicit",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "run",
            "--solve",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--cluster",
            str(cluster_override),
            "--dry-run",
            "--format",
            "json",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr
    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][:4] == ["mpirun", "--cluster-explicit", "-np", "4"]


def test_validate_cluster_rejects_unparseable_inline_launcher(tmp_path):
    """!
    @brief Test that cluster validation rejects malformed inline launcher quoting.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    cluster_invalid = tmp_path / "cluster_bad_launcher.yml"
    cluster_invalid.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup: []",
                "  launcher: '\"mpirun -mca pml ucx'",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(["validate", "--cluster", str(cluster_invalid)])
    assert result.returncode == 1
    assert "execution.launcher is not shell-parseable" in result.stderr


def test_validate_cluster_rejects_whitespace_packed_launcher_arg(tmp_path):
    """!
    @brief Test that cluster validation rejects launcher_args items containing embedded whitespace.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    cluster_invalid = tmp_path / "cluster_bad_launcher_args.yml"
    cluster_invalid.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup: []",
                "  launcher: \"mpirun\"",
                "  launcher_args: [\"-mca pml ucx\"]",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(["validate", "--cluster", str(cluster_invalid)])
    assert result.returncode == 1
    assert "split whitespace-separated arguments into separate list items" in result.stderr


def test_validate_cluster_warns_on_sample_placeholder_values(tmp_path):
    """!
    @brief Test that cluster validation warns when sample placeholder values remain in use.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    cluster_placeholder = tmp_path / "cluster_placeholder.yml"
    cluster_placeholder.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"my_project_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: \"user@example.edu\"",
                "  mail_type: \"END,FAIL\"",
                "",
                "execution:",
                "  module_setup: []",
                "  launcher: \"srun\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(["validate", "--cluster", str(cluster_placeholder)])
    assert result.returncode == 0, result.stderr
    assert "[WARNING]" in result.stderr
    assert "my_project_account" in result.stderr
    assert "user@example.edu" in result.stderr


def test_validate_cluster_rejects_invalid_walltime_guard_values(tmp_path):
    """!
    @brief Test that cluster validation rejects malformed walltime guard settings.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    cluster_invalid = tmp_path / "cluster_bad_walltime_guard.yml"
    cluster_invalid.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup: []",
                "  launcher: \"srun\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "  walltime_guard:",
                "    warmup_steps: 0",
                "    multiplier: 6.0",
                "    min_seconds: -5",
                "    estimator_alpha: 0.0",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(["validate", "--cluster", str(cluster_invalid)])
    assert result.returncode == 1
    assert "execution.walltime_guard.warmup_steps must be a positive integer" in result.stderr
    assert "execution.walltime_guard.multiplier must be <= 5.0" in result.stderr
    assert "execution.walltime_guard.min_seconds must be a positive number" in result.stderr
    assert "execution.walltime_guard.estimator_alpha must be in (0, 1]" in result.stderr


def test_validate_rejects_invalid_shared_runtime_execution_config(tmp_path):
    """!
    @brief Test that validate reports malformed .picurv-execution.yml content.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    (tmp_path / ".picurv-execution.yml").write_text(
        "\n".join(
            [
                "default_execution:",
                "  launcher: 17",
                "",
            ]
        ),
        encoding="utf-8",
    )
    result = run_picurv(
        [
            "validate",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 1
    assert "runtime_execution" in result.stderr
    assert "default_execution.launcher must be a string" in result.stderr


def test_cluster_no_submit_manifest_and_scripts_use_stage_specific_counts(tmp_path):
    """!
    @brief Test that cluster no submit manifest and scripts use stage specific counts.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    cluster_override = tmp_path / "cluster_tmp_ntasks4.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher: \"srun\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )

    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--cluster",
            str(cluster_override),
            "--num-procs",
            "4",
            "--no-submit",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0

    runs_dir = tmp_path / "runs"
    run_dirs = [p for p in runs_dir.iterdir() if p.is_dir()]
    assert len(run_dirs) == 1
    run_dir = run_dirs[0]

    manifest = json.loads((run_dir / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["num_procs"] == 4
    assert manifest["solver_num_procs"] == 4
    assert manifest["post_num_procs"] == 4

    solver_script = (run_dir / "scheduler" / "solver.sbatch").read_text(encoding="utf-8")
    assert "#SBATCH --ntasks-per-node=4" in solver_script
    assert f"#SBATCH --output={run_dir / 'scheduler' / 'solver_%j.out'}" in solver_script
    assert f"#SBATCH --error={run_dir / 'scheduler' / 'solver_%j.err'}" in solver_script
    assert "export PICURV_JOB_START_EPOCH=$(date +%s)" in solver_script
    assert "export PICURV_WALLTIME_LIMIT_SECONDS=600" in solver_script
    assert "srun -n 4 " in solver_script

    post_script = (run_dir / "scheduler" / "post.sbatch").read_text(encoding="utf-8")
    assert "#SBATCH --nodes=1" in post_script
    assert "#SBATCH --ntasks-per-node=4" in post_script
    assert f"#SBATCH --output={run_dir / 'scheduler' / 'post_%j.out'}" in post_script
    assert f"#SBATCH --error={run_dir / 'scheduler' / 'post_%j.err'}" in post_script
    assert "PICURV_JOB_START_EPOCH" not in post_script
    assert "srun -n 4 " in post_script

    control_file = next((run_dir / "config").glob("*.control"))
    control_text = control_file.read_text(encoding="utf-8")
    assert "-walltime_guard_enabled true" in control_text
    assert "-walltime_guard_warmup_steps 10" in control_text
    assert "-walltime_guard_multiplier 2.0" in control_text
    assert "-walltime_guard_min_seconds 60.0" in control_text
    assert "-walltime_guard_estimator_alpha 0.35" in control_text


def create_staged_run_dir(
    tmp_path: Path,
    name: str = "demo_run",
    launch_mode: str = "slurm",
    solve_meta=None,
    post_meta=None,
    include_solve_script: bool = True,
    include_post_script: bool = True,
) -> Path:
    """!
    @brief Create a staged run directory with scheduler metadata for submit tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] name Argument passed to `create_staged_run_dir()`.
    @param[in] launch_mode Argument passed to `create_staged_run_dir()`.
    @param[in] solve_meta Argument passed to `create_staged_run_dir()`.
    @param[in] post_meta Argument passed to `create_staged_run_dir()`.
    @param[in] include_solve_script Argument passed to `create_staged_run_dir()`.
    @param[in] include_post_script Argument passed to `create_staged_run_dir()`.
    @return Value returned by `create_staged_run_dir()`.
    """
    run_dir = tmp_path / "runs" / name
    scheduler_dir = run_dir / "scheduler"
    scheduler_dir.mkdir(parents=True)

    solver_script = scheduler_dir / "solver.sbatch"
    post_script = scheduler_dir / "post.sbatch"
    if include_solve_script:
        solver_script.write_text("#!/bin/bash\n", encoding="utf-8")
    if include_post_script:
        post_script.write_text("#!/bin/bash\n", encoding="utf-8")

    submission = {"launch_mode": launch_mode, "stages": {}}
    if solve_meta is not False:
        stage_meta = {"script": str(solver_script), "submitted": False}
        if solve_meta:
            stage_meta.update(solve_meta)
        submission["stages"]["solve"] = stage_meta
    if post_meta is not False:
        stage_meta = {"script": str(post_script), "submitted": False}
        if post_meta:
            stage_meta.update(post_meta)
        submission["stages"]["post-process"] = stage_meta

    (scheduler_dir / "submission.json").write_text(json.dumps(submission, indent=2) + "\n", encoding="utf-8")
    return run_dir


def create_staged_study_dir(
    tmp_path: Path,
    name: str = "demo_study",
    launch_mode: str = "slurm",
    solve_meta=None,
    post_meta=None,
    include_solve_script: bool = True,
    include_post_script: bool = True,
) -> Path:
    """!
    @brief Create a staged study directory with scheduler metadata for submit tests.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] name Argument passed to `create_staged_study_dir()`.
    @param[in] launch_mode Argument passed to `create_staged_study_dir()`.
    @param[in] solve_meta Argument passed to `create_staged_study_dir()`.
    @param[in] post_meta Argument passed to `create_staged_study_dir()`.
    @param[in] include_solve_script Argument passed to `create_staged_study_dir()`.
    @param[in] include_post_script Argument passed to `create_staged_study_dir()`.
    @return Value returned by `create_staged_study_dir()`.
    """
    study_dir = tmp_path / "studies" / name
    scheduler_dir = study_dir / "scheduler"
    scheduler_dir.mkdir(parents=True)

    solver_script = scheduler_dir / "solver_array.sbatch"
    post_script = scheduler_dir / "post_array.sbatch"
    if include_solve_script:
        solver_script.write_text("#!/bin/bash\n", encoding="utf-8")
    if include_post_script:
        post_script.write_text("#!/bin/bash\n", encoding="utf-8")

    submission = {
        "launch_mode": launch_mode,
        "study_id": name,
        "solver_array": {"script": str(solver_script), "submitted": False},
        "post_array": {"script": str(post_script), "submitted": False},
    }
    if solve_meta:
        submission["solver_array"].update(solve_meta)
    if post_meta:
        submission["post_array"].update(post_meta)

    (scheduler_dir / "submission.json").write_text(json.dumps(submission, indent=2) + "\n", encoding="utf-8")
    (study_dir / "study_manifest.json").write_text(
        json.dumps({"study_id": name, "submission": submission}, indent=2) + "\n",
        encoding="utf-8",
    )
    return study_dir


def test_submit_sbatch_process_boundary_parses_job_id(tmp_path, monkeypatch):
    """!
    @brief Test that submit_sbatch calls a real `sbatch` subprocess and parses its job id.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    picurv = load_picurv_module()
    script_path = tmp_path / "solver.sbatch"
    script_path.write_text("#!/bin/bash\n", encoding="utf-8")
    env, log_path = make_fake_sbatch_env(tmp_path, mode="ok")
    for key, value in env.items():
        monkeypatch.setenv(key, value)

    metadata = picurv.submit_sbatch(str(script_path), dependency="7001")

    assert metadata["job_id"] == "1002"
    assert metadata["command"] == ["sbatch", "--dependency=afterok:7001", str(script_path)]
    assert log_path.read_text(encoding="utf-8").strip() == f"--dependency=afterok:7001 {script_path}"


def test_submit_sbatch_rejects_unparseable_output(tmp_path, monkeypatch):
    """!
    @brief Test that submit_sbatch exits when sbatch output does not contain a job id.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    picurv = load_picurv_module()
    script_path = tmp_path / "solver.sbatch"
    script_path.write_text("#!/bin/bash\n", encoding="utf-8")
    env, _ = make_fake_sbatch_env(tmp_path, mode="malformed")
    for key, value in env.items():
        monkeypatch.setenv(key, value)

    with pytest.raises(SystemExit) as exc_info:
        picurv.submit_sbatch(str(script_path))

    assert exc_info.value.code == 1


def test_submit_sbatch_propagates_nonzero_exit_code(tmp_path, monkeypatch):
    """!
    @brief Test that submit_sbatch propagates sbatch subprocess failures.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    picurv = load_picurv_module()
    script_path = tmp_path / "solver.sbatch"
    script_path.write_text("#!/bin/bash\n", encoding="utf-8")
    env, _ = make_fake_sbatch_env(tmp_path, mode="fail")
    env["SBATCH_EXIT_CODE"] = "9"
    env["SBATCH_ERROR_TEXT"] = "scheduler unavailable"
    for key, value in env.items():
        monkeypatch.setenv(key, value)

    with pytest.raises(SystemExit) as exc_info:
        picurv.submit_sbatch(str(script_path))

    assert exc_info.value.code == 9


def test_submit_run_dir_dry_run_prints_planned_sbatch_calls(tmp_path):
    """!
    @brief Test that submit dry-run prints solver and dependent post sbatch commands.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(tmp_path)
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)
    assert result.returncode == 0
    assert "solver.sbatch" in result.stdout
    assert "post.sbatch" in result.stdout
    assert "--dependency=afterok:<new solve job id>" in result.stdout


def test_submit_local_run_dir_dry_run_prints_planned_commands(tmp_path):
    """!
    @brief Test that local submit dry-run prints staged local commands.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        launch_mode="local",
        solve_meta={"command": ["python3", "-c", "print('solve')"], "log_file": "scheduler/solve.log"},
        post_meta={"command": ["python3", "-c", "print('post')"], "log_file": "scheduler/post.log"},
    )

    result = run_picurv(["submit", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    assert "python3 -c" in result.stdout
    assert "solve" in result.stdout
    assert "post" in result.stdout
    assert "No local commands were executed" in result.stdout


def test_submit_local_run_stage_solve_executes_staged_command(tmp_path):
    """!
    @brief Test that local submit executes a staged solve command and updates metadata.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        launch_mode="local",
        solve_meta={"command": ["fake-solver", "-control_file", "config/demo.control"], "log_file": "scheduler/solve.log"},
        post_meta=False,
    )
    calls = []

    def fake_execute_command(command, run_dir_arg, log_filename, monitor_cfg=None):
        """!
        @brief Record local staged execution without launching.
        @param[in] command Argument passed to `fake_execute_command()`.
        @param[in] run_dir_arg Argument passed to `fake_execute_command()`.
        @param[in] log_filename Argument passed to `fake_execute_command()`.
        @param[in] monitor_cfg Argument passed to `fake_execute_command()`.
        """
        calls.append(
            {
                "command": command,
                "run_dir": run_dir_arg,
                "log_filename": log_filename,
                "monitor_cfg": monitor_cfg,
            }
        )

    original_execute = picurv.execute_command
    picurv.execute_command = fake_execute_command
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=str(run_dir), study_dir=None, stage="solve", force=False, dry_run=False)
        )
    finally:
        picurv.execute_command = original_execute

    assert calls == [
        {
            "command": ["fake-solver", "-control_file", "config/demo.control"],
            "run_dir": str(run_dir),
            "log_filename": "scheduler/solve.log",
            "monitor_cfg": None,
        }
    ]
    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["stages"]["solve"]["submitted"] is True
    assert submission["stages"]["solve"]["executed"] is True


def test_submit_local_run_stage_all_executes_solve_then_post(tmp_path):
    """!
    @brief Test that local submit all executes solve then post in order.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        launch_mode="local",
        solve_meta={"command": ["fake-solver"], "log_file": "scheduler/solve.log"},
        post_meta={"command": ["fake-post"], "log_file": "scheduler/post.log"},
    )
    calls = []

    def fake_execute_command(command, run_dir_arg, log_filename, monitor_cfg=None):
        """!
        @brief Record local staged execution without launching.
        @param[in] command Argument passed to `fake_execute_command()`.
        @param[in] run_dir_arg Argument passed to `fake_execute_command()`.
        @param[in] log_filename Argument passed to `fake_execute_command()`.
        @param[in] monitor_cfg Argument passed to `fake_execute_command()`.
        """
        calls.append((command, log_filename))

    original_execute = picurv.execute_command
    picurv.execute_command = fake_execute_command
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=str(run_dir), study_dir=None, stage="all", force=False, dry_run=False)
        )
    finally:
        picurv.execute_command = original_execute

    assert calls == [(["fake-solver"], "scheduler/solve.log"), (["fake-post"], "scheduler/post.log")]
    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["stages"]["solve"]["submitted"] is True
    assert submission["stages"]["post-process"]["submitted"] is True
    assert submission["stages"]["post-process"]["executed"] is True


def test_submit_local_run_stage_all_selects_the_staged_stages(tmp_path):
    """!
    @brief Test that submit all on a one-stage local staged run selects that stage alone.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    for name, solve_meta, post_meta, staged in (
        ("solve_only", {"command": ["fake-solver"], "log_file": "scheduler/solve.log"}, False, "solve"),
        ("post_only", False, {"command": ["fake-post"], "log_file": "scheduler/post.log"}, "post-process"),
    ):
        run_dir = create_staged_run_dir(
            tmp_path, name=name, launch_mode="local", solve_meta=solve_meta, post_meta=post_meta,
        )
        result = run_picurv(["submit", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)
        assert result.returncode == 0, result.stderr
        assert f"Requested stages    : {staged}\n" in result.stdout


def test_submit_run_stage_all_with_nothing_staged_names_the_restage_commands(tmp_path):
    """!
    @brief Test that submit all on a target that staged no stage says how to stage one.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(tmp_path, launch_mode="local", solve_meta=False, post_meta=False)
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)
    assert result.returncode == 1
    assert "submission metadata records none" in result.stderr
    assert "picurv run --solve ... --no-submit" in result.stderr


def test_submit_local_run_explicit_absent_stage_hint_names_requested_stage(tmp_path):
    """!
    @brief Test that explicit submit requests name the absent requested stage.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    post_only_run_dir = create_staged_run_dir(
        tmp_path,
        name="post_only",
        launch_mode="local",
        solve_meta=False,
        post_meta={"command": ["fake-post"], "log_file": "scheduler/post.log"},
    )
    solve_result = run_picurv(
        ["submit", "--run-dir", str(post_only_run_dir), "--stage", "solve", "--dry-run"],
        cwd=tmp_path,
    )
    assert solve_result.returncode == 1
    assert "solve stage was requested" in solve_result.stderr
    assert "does not record a staged solve" in solve_result.stderr

    solve_only_run_dir = create_staged_run_dir(
        tmp_path,
        name="solve_only",
        launch_mode="local",
        solve_meta={"command": ["fake-solver"], "log_file": "scheduler/solve.log"},
        post_meta=False,
    )
    post_result = run_picurv(
        ["submit", "--run-dir", str(solve_only_run_dir), "--stage", "post-process", "--dry-run"],
        cwd=tmp_path,
    )
    assert post_result.returncode == 1
    assert "post-process stage was requested" in post_result.stderr
    assert "does not record a staged post-process" in post_result.stderr


def test_submit_local_post_stage_waits_only_for_a_pending_staged_solve(tmp_path):
    """!
    @brief Test that submitting a post stage is refused only while its staged solve is pending.

    A post staged on its own reads a run solved earlier, so it is accepted. A post staged
    together with a solve that has not run yet reports the dependency, not a missing command.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    post_only = create_staged_run_dir(
        tmp_path,
        name="post_only",
        launch_mode="local",
        solve_meta=False,
        post_meta={"command": ["fake-post"], "log_file": "scheduler/post.log"},
    )
    result = run_picurv(
        ["submit", "--run-dir", str(post_only), "--stage", "post-process", "--dry-run"],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    pending = create_staged_run_dir(
        tmp_path,
        name="solve_pending",
        launch_mode="local",
        solve_meta={"command": ["fake-solver"], "log_file": "scheduler/solve.log"},
        post_meta={"command": ["fake-post"], "log_file": "scheduler/post.log"},
    )
    result = run_picurv(
        ["submit", "--run-dir", str(pending), "--stage", "post-process", "--dry-run"],
        cwd=tmp_path,
    )
    assert result.returncode == 1
    assert "staged solve has not run yet" in result.stderr
    assert "scheduler.post-process.dependency" in result.stderr


def test_submit_run_stage_solve_only_updates_submission_metadata(tmp_path):
    """!
    @brief Test that submit can launch only the staged solve job.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_submit_run_stage_solve_only_updates_submission_metadata()`.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(tmp_path)
    calls = []

    def fake_submit_sbatch(script_path, dependency=None, dependency_type="afterok"):
        """!
        @brief Record staged submissions without calling Slurm.
        @param[in] script_path Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency_type Slurm dependency type passed to `fake_submit_sbatch()`.
        @return Value returned by `fake_submit_sbatch()`.
        """
        calls.append({"script": script_path, "dependency": dependency})
        return {
            "command": ["sbatch", script_path],
            "returncode": 0,
            "stdout": "Submitted batch job 501",
            "stderr": "",
            "script": script_path,
            "job_id": "501",
        }

    original_submit = picurv.submit_sbatch
    picurv.submit_sbatch = fake_submit_sbatch
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=str(run_dir), study_dir=None, stage="solve", force=False, dry_run=False)
        )
    finally:
        picurv.submit_sbatch = original_submit

    assert calls == [{"script": str(run_dir / "scheduler" / "solver.sbatch"), "dependency": None}]
    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["stages"]["solve"]["submitted"] is True
    assert submission["stages"]["solve"]["job_id"] == "501"
    assert submission["stages"]["post-process"]["submitted"] is False


def test_submit_run_stage_all_adds_post_dependency_on_new_solve_job(tmp_path):
    """!
    @brief Test that submit all submits solve first and chains post to the new solve job id.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_submit_run_stage_all_adds_post_dependency_on_new_solve_job()`.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(tmp_path)
    calls = []
    job_ids = iter(["601", "602"])

    def fake_submit_sbatch(script_path, dependency=None, dependency_type="afterok"):
        """!
        @brief Record staged submissions without calling Slurm.
        @param[in] script_path Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency_type Slurm dependency type passed to `fake_submit_sbatch()`.
        @return Value returned by `fake_submit_sbatch()`.
        """
        job_id = next(job_ids)
        calls.append({"script": script_path, "dependency": dependency, "job_id": job_id})
        return {
            "command": ["sbatch", script_path],
            "returncode": 0,
            "stdout": f"Submitted batch job {job_id}",
            "stderr": "",
            "script": script_path,
            "job_id": job_id,
        }

    original_submit = picurv.submit_sbatch
    picurv.submit_sbatch = fake_submit_sbatch
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=str(run_dir), study_dir=None, stage="all", force=False, dry_run=False)
        )
    finally:
        picurv.submit_sbatch = original_submit

    assert calls == [
        {"script": str(run_dir / "scheduler" / "solver.sbatch"), "dependency": None, "job_id": "601"},
        {"script": str(run_dir / "scheduler" / "post.sbatch"), "dependency": "601", "job_id": "602"},
    ]
    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["stages"]["solve"]["job_id"] == "601"
    assert submission["stages"]["post-process"]["job_id"] == "602"
    assert submission["stages"]["post-process"]["dependency"] == "afterok:601"


def test_submit_run_stage_all_slurm_selects_the_staged_stages(tmp_path):
    """!
    @brief Test that Slurm submit all on a one-stage staged run selects that stage alone.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    solve_only_run_dir = create_staged_run_dir(tmp_path, name="slurm_solve_only", post_meta=False)
    solve_only_result = run_picurv(["submit", "--run-dir", str(solve_only_run_dir), "--dry-run"], cwd=tmp_path)
    assert solve_only_result.returncode == 0, solve_only_result.stderr
    assert "Requested stages    : solve\n" in solve_only_result.stdout

    post_only_run_dir = create_staged_run_dir(tmp_path, name="slurm_post_only", solve_meta=False)
    post_only_result = run_picurv(["submit", "--run-dir", str(post_only_run_dir), "--dry-run"], cwd=tmp_path)
    assert post_only_result.returncode == 0, post_only_result.stderr
    assert "Requested stages    : post-process\n" in post_only_result.stdout


def test_submit_post_process_waits_only_for_a_staged_solve(tmp_path):
    """!
    @brief Test the Slurm post submission dependency rule.

    A staged solve that was never submitted blocks the post job unless --force is given;
    a post staged on its own is submitted without a dependency.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(tmp_path)
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--stage", "post-process", "--dry-run"], cwd=tmp_path)
    assert result.returncode == 1
    assert "staged solve has not been submitted" in result.stderr
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--stage", "post-process", "--dry-run", "--force"],
                        cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "--dependency" not in result.stdout

    post_only = create_staged_run_dir(tmp_path, name="post_only_slurm", solve_meta=False)
    result = run_picurv(["submit", "--run-dir", str(post_only), "--stage", "post-process", "--dry-run"],
                        cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "--dependency" not in result.stdout


def test_submit_post_process_drops_the_dependency_on_a_solve_that_already_ended(tmp_path):
    """!
    @brief A post submitted after its solve left the queue does not depend on that job.
    @details Slurm forgets a finished job after MinJobAge and then rejects any dependency on
             it, so `submit --stage post-process` long after the solve failed on the cluster.
             A completed solve is dropped from the dependency, a failed one is refused
             unless --force, and a job still queued keeps it.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    tools = tmp_path / "tools"
    tools.mkdir()

    def slurm(queued: str, ended: str) -> dict:
        """!
        @brief Install fake `squeue` and `sacct` that print fixed output.
        @param[in] queued What `squeue` prints for the recorded job.
        @param[in] ended What `sacct` prints for it.
        @return Environment override putting the fakes first on PATH.
        """
        (tools / "squeue").write_text(f'#!/bin/sh\nprintf "{queued}"\n', encoding="utf-8")
        (tools / "sacct").write_text(f'#!/bin/sh\nprintf "{ended}"\n', encoding="utf-8")
        for tool in ("squeue", "sacct"):
            (tools / tool).chmod(0o755)
        return {"PATH": f"{tools}{os.pathsep}{os.environ['PATH']}"}

    run_dir = create_staged_run_dir(tmp_path, solve_meta={"submitted": True, "job_id": "777"})
    command = ["submit", "--run-dir", str(run_dir), "--stage", "post-process", "--dry-run"]

    result = run_picurv(command, cwd=tmp_path, env=slurm("", "COMPLETED\\n"))
    assert result.returncode == 0, result.stderr
    assert "Solve job 777 has completed" in result.stdout
    assert "--dependency" not in result.stdout

    result = run_picurv(command, cwd=tmp_path, env=slurm("RUNNING\\n", ""))
    assert result.returncode == 0, result.stderr
    assert "--dependency=afterok:777" in result.stdout

    result = run_picurv(command, cwd=tmp_path, env=slurm("", "TIMEOUT\\n"))
    assert result.returncode == 1
    assert "ended TIMEOUT" in result.stderr
    result = run_picurv(command + ["--force"], cwd=tmp_path, env=slurm("", "TIMEOUT\\n"))
    assert result.returncode == 0, result.stderr
    assert "--dependency" not in result.stdout

    result = run_picurv(command, cwd=tmp_path, env=slurm("", ""))
    assert result.returncode == 0, result.stderr
    assert "no longer queued" in result.stderr
    assert "--dependency" not in result.stdout


def test_submit_refuses_already_submitted_stage_without_force(tmp_path):
    """!
    @brief Test that submit protects against duplicate submission unless forced.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "777"},
    )
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--stage", "solve"], cwd=tmp_path)
    assert result.returncode == 1
    assert "already recorded as submitted" in result.stderr


def test_submit_force_resubmits_recorded_stage(tmp_path):
    """!
    @brief Test that --force allows re-submitting an already-submitted stage.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_submit_force_resubmits_recorded_stage()`.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "777"},
    )
    calls = []

    def fake_submit_sbatch(script_path, dependency=None, dependency_type="afterok"):
        """!
        @brief Record forced re-submission without calling Slurm.
        @param[in] script_path Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency_type Slurm dependency type passed to `fake_submit_sbatch()`.
        @return Value returned by `fake_submit_sbatch()`.
        """
        calls.append({"script": script_path, "dependency": dependency})
        return {
            "command": ["sbatch", script_path],
            "returncode": 0,
            "stdout": "Submitted batch job 778",
            "stderr": "",
            "script": script_path,
            "job_id": "778",
        }

    original_submit = picurv.submit_sbatch
    picurv.submit_sbatch = fake_submit_sbatch
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=str(run_dir), study_dir=None, stage="solve", force=True, dry_run=False)
        )
    finally:
        picurv.submit_sbatch = original_submit

    assert calls == [{"script": str(run_dir / "scheduler" / "solver.sbatch"), "dependency": None}]
    submission = json.loads((run_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    assert submission["stages"]["solve"]["job_id"] == "778"
    assert submission["stages"]["solve"]["submitted"] is True


def test_submit_study_dir_updates_submission_and_manifest(tmp_path):
    """!
    @brief Test that study submit updates both scheduler submission.json and study_manifest.json.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return Value returned by `test_submit_study_dir_updates_submission_and_manifest()`.
    """
    picurv = load_picurv_module()
    study_dir = create_staged_study_dir(tmp_path)
    calls = []
    job_ids = iter(["801", "802"])

    def fake_submit_sbatch(script_path, dependency=None, dependency_type="afterok"):
        """!
        @brief Record study submissions without calling Slurm.
        @param[in] script_path Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency_type Slurm dependency type passed to `fake_submit_sbatch()`.
        @return Value returned by `fake_submit_sbatch()`.
        """
        job_id = next(job_ids)
        calls.append({"script": script_path, "dependency": dependency, "job_id": job_id})
        return {
            "command": ["sbatch", script_path],
            "returncode": 0,
            "stdout": f"Submitted batch job {job_id}",
            "stderr": "",
            "script": script_path,
            "job_id": job_id,
        }

    original_submit = picurv.submit_sbatch
    picurv.submit_sbatch = fake_submit_sbatch
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=None, study_dir=str(study_dir), stage="all", force=False, dry_run=False)
        )
    finally:
        picurv.submit_sbatch = original_submit

    assert calls == [
        {"script": str(study_dir / "scheduler" / "solver_array.sbatch"), "dependency": None, "job_id": "801"},
        {"script": str(study_dir / "scheduler" / "post_array.sbatch"), "dependency": "801", "job_id": "802"},
    ]
    submission = json.loads((study_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    manifest = json.loads((study_dir / "study_manifest.json").read_text(encoding="utf-8"))
    assert submission["solver_array"]["job_id"] == "801"
    assert submission["post_array"]["job_id"] == "802"
    assert submission["post_array"]["dependency"] == "afterok:801"
    assert manifest["submission"]["solver_array"]["job_id"] == "801"
    assert manifest["submission"]["post_array"]["job_id"] == "802"


def test_submit_study_dir_submits_the_latest_staged_set_and_chains_metrics(tmp_path):
    """!
    @brief Test that a study continuation staged with --no-submit is what submit submits.

    `sweep --continue` records its scripts in submission_continue.json. Staged after the
    original set, it is the one submitted; its metrics aggregation follows the post array
    with afterany, and the job ids are written back to that set and the manifest.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    import os
    picurv = load_picurv_module()
    study_dir = create_staged_study_dir(tmp_path)
    scheduler = study_dir / "scheduler"
    scripts = {name: scheduler / f"{name}.sbatch"
               for name in ("solver_continue_array", "post_continue_array", "metrics_continue_aggregate")}
    for path in scripts.values():
        path.write_text("#!/bin/bash\n", encoding="utf-8")
    continuation = {
        "launch_mode": "slurm",
        "continuation": True,
        "solver_continue_array": {"script": str(scripts["solver_continue_array"]), "submitted": False},
        "post_continue_array": {"script": str(scripts["post_continue_array"]), "submitted": False},
        "metrics_aggregate": {"script": str(scripts["metrics_continue_aggregate"]), "submitted": False},
    }
    continue_path = scheduler / "submission_continue.json"
    continue_path.write_text(json.dumps(continuation), encoding="utf-8")
    original = scheduler / "submission.json"
    os.utime(original, (original.stat().st_mtime - 60,) * 2)
    calls = []
    job_ids = iter(["901", "902", "903"])

    def fake_submit_sbatch(script_path, dependency=None, dependency_type="afterok"):
        """!
        @brief Record study submissions without calling Slurm.
        @param[in] script_path Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency Argument passed to `fake_submit_sbatch()`.
        @param[in] dependency_type Slurm dependency type passed to `fake_submit_sbatch()`.
        @return Value returned by `fake_submit_sbatch()`.
        """
        job_id = next(job_ids)
        calls.append((Path(script_path).name, dependency, dependency_type))
        return {"command": ["sbatch", script_path], "returncode": 0, "stdout": "", "stderr": "",
                "script": script_path, "job_id": job_id}

    original_submit = picurv.submit_sbatch
    picurv.submit_sbatch = fake_submit_sbatch
    try:
        picurv.submit_staged_jobs(
            SimpleNamespace(run_dir=None, study_dir=str(study_dir), stage="all", force=False, dry_run=False)
        )
    finally:
        picurv.submit_sbatch = original_submit

    assert calls == [
        ("solver_continue_array.sbatch", None, "afterok"),
        ("post_continue_array.sbatch", "901", "afterok"),
        ("metrics_continue_aggregate.sbatch", "902", "afterany"),
    ]
    recorded = json.loads(continue_path.read_text(encoding="utf-8"))
    assert recorded["metrics_aggregate"]["dependency"] == "afterany:902"
    assert json.loads(original.read_text(encoding="utf-8"))["solver_array"]["submitted"] is False
    manifest = json.loads((study_dir / "study_manifest.json").read_text(encoding="utf-8"))
    assert manifest["continuation"]["submission"]["post_continue_array"]["job_id"] == "902"


def test_submit_rejects_malformed_local_or_missing_submission_metadata(tmp_path):
    """!
    @brief Test that submit fails cleanly for malformed local or missing submission metadata.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    local_run_dir = create_staged_run_dir(tmp_path, name="local_run", launch_mode="local")
    local_result = run_picurv(["submit", "--run-dir", str(local_run_dir), "--dry-run"], cwd=tmp_path)
    assert local_result.returncode == 1
    assert "scheduler.solve.command" in local_result.stderr

    malformed_run_dir = tmp_path / "runs" / "missing_meta"
    (malformed_run_dir / "scheduler").mkdir(parents=True)
    malformed_result = run_picurv(["submit", "--run-dir", str(malformed_run_dir), "--dry-run"], cwd=tmp_path)
    assert malformed_result.returncode == 1
    assert "does not contain scheduler submission metadata" in malformed_result.stderr


def test_cancel_run_dir_dry_run_prints_requested_stage_commands(tmp_path):
    """!
    @brief Test that cancel dry-run prints the recorded scancel commands for requested stages.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "901"},
        post_meta={"submitted": True, "job_id": "902"},
    )

    result = run_picurv(["cancel", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)

    assert result.returncode == 0
    assert "Would run: scancel 901  # stage(s): solve" in result.stdout
    assert "Would run: scancel 902  # stage(s): post-process" in result.stdout
    assert "Dry-run only. No jobs were canceled." in result.stdout


def test_cancel_stage_solve_uses_scancel_stubbed_at_process_boundary(tmp_path):
    """!
    @brief Test that cancel can target the solve stage through a process-boundary scancel stub.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "911"},
        post_meta={"submitted": True, "job_id": "922"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(
        ["cancel", "--run-dir", str(run_dir), "--stage", "solve"],
        cwd=tmp_path,
        env=env,
    )

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").strip() == "911"
    assert "Canceled Slurm job 911 for stage(s): solve" in result.stdout


def test_cancel_stage_solve_graceful_sends_runtime_shutdown_signal(tmp_path):
    """!
    @brief Test that graceful solver cancellation sends SIGUSR1 through scancel.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "915"},
        post_meta={"submitted": True, "job_id": "925"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(
        ["cancel", "--run-dir", str(run_dir), "--stage", "solve", "--graceful"],
        cwd=tmp_path,
        env=env,
    )

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").strip() == "--signal=USR1 --full 915"
    assert "Requested graceful shutdown for Slurm job 915" in result.stdout
    assert "latest safe off-cadence step" in result.stdout


def test_cancel_stage_post_process_uses_scancel_stubbed_at_process_boundary(tmp_path):
    """!
    @brief Test that cancel can target the post-process stage through a process-boundary scancel stub.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "933"},
        post_meta={"submitted": True, "job_id": "944"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(
        ["cancel", "--run-dir", str(run_dir), "--stage", "post-process"],
        cwd=tmp_path,
        env=env,
    )

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").strip() == "944"
    assert "Canceled Slurm job 944 for stage(s): post-process" in result.stdout


def test_cancel_stage_post_process_graceful_still_uses_hard_cancel(tmp_path):
    """!
    @brief Test that graceful mode does not change post-process cancellation.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "936"},
        post_meta={"submitted": True, "job_id": "946"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(
        ["cancel", "--run-dir", str(run_dir), "--stage", "post-process", "--graceful"],
        cwd=tmp_path,
        env=env,
    )

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").strip() == "946"
    assert "Canceled Slurm job 946 for stage(s): post-process" in result.stdout


def test_cancel_stage_all_graceful_mixes_solver_signal_and_post_cancel(tmp_path):
    """!
    @brief Test that graceful all-stage cancellation only signals solver jobs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "951"},
        post_meta={"submitted": True, "job_id": "952"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(["cancel", "--run-dir", str(run_dir), "--graceful"], cwd=tmp_path, env=env)

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").splitlines() == ["--signal=USR1 --full 951", "952"]
    assert "Requested graceful shutdown for Slurm job 951 for stage(s): solve" in result.stdout
    assert "Canceled Slurm job 952 for stage(s): post-process" in result.stdout


def test_cancel_graceful_dry_run_prints_exact_signal_command(tmp_path):
    """!
    @brief Test that dry-run graceful cancellation reports the exact scancel command.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "961"},
        post_meta={"submitted": True, "job_id": "962"},
    )

    result = run_picurv(["cancel", "--run-dir", str(run_dir), "--stage", "solve", "--graceful", "--dry-run"], cwd=tmp_path)

    assert result.returncode == 0, result.stderr
    assert "Would run: scancel --signal=USR1 --full 961  # stage(s): solve" in result.stdout
    assert "Dry-run only. No jobs were canceled." in result.stdout


def test_cancel_stage_all_deduplicates_recorded_job_ids(tmp_path):
    """!
    @brief Test that cancel --stage all de-duplicates shared recorded job ids.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "955"},
        post_meta={"submitted": True, "job_id": "955"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)

    result = run_picurv(["cancel", "--run-dir", str(run_dir)], cwd=tmp_path, env=env)

    assert result.returncode == 0, result.stderr
    assert log_path.read_text(encoding="utf-8").splitlines() == ["955"]
    assert "Canceled Slurm job 955 for stage(s): solve, post-process" in result.stdout


def test_cancel_rejects_non_slurm_or_missing_submission_metadata(tmp_path):
    """!
    @brief Test that cancel fails cleanly for local launch metadata or missing submission metadata.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    local_run_dir = create_staged_run_dir(tmp_path, name="local_cancel", launch_mode="local")
    local_result = run_picurv(["cancel", "--run-dir", str(local_run_dir), "--dry-run"], cwd=tmp_path)
    assert local_result.returncode == 1
    assert "is not Slurm" in local_result.stderr

    malformed_run_dir = tmp_path / "runs" / "missing_cancel_meta"
    (malformed_run_dir / "scheduler").mkdir(parents=True)
    malformed_result = run_picurv(["cancel", "--run-dir", str(malformed_run_dir)], cwd=tmp_path)
    assert malformed_result.returncode == 1
    assert "does not contain scheduler submission metadata" in malformed_result.stderr


def test_cancel_fails_when_requested_stages_have_no_recorded_submitted_job_ids(tmp_path):
    """!
    @brief Test that cancel fails when the requested stages have no submitted job ids to cancel.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": False},
        post_meta={"submitted": True},
    )

    result = run_picurv(["cancel", "--run-dir", str(run_dir), "--stage", "solve"], cwd=tmp_path)

    assert result.returncode == 1
    assert "Skipping stage 'solve': job was generated but not submitted" in result.stdout
    assert "No submitted Slurm job IDs were found" in result.stderr


def test_cancel_run_jobs_module_dry_run_reports_requested_stage_commands(tmp_path, capsys):
    """!
    @brief Test that direct cancel_run_jobs dry-run reports the selected stage commands.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] capsys Pytest output-capture fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "1201"},
        post_meta={"submitted": True, "job_id": "1202"},
    )

    picurv.cancel_run_jobs(SimpleNamespace(run_dir=str(run_dir), stage="all", dry_run=True))

    captured = capsys.readouterr()
    assert "Would run: scancel 1201  # stage(s): solve" in captured.out
    assert "Would run: scancel 1202  # stage(s): post-process" in captured.out
    assert "Dry-run only. No jobs were canceled." in captured.out


def test_cancel_run_jobs_module_uses_scancel_process_boundary(tmp_path, monkeypatch, capsys):
    """!
    @brief Test that direct cancel_run_jobs uses a real `scancel` subprocess.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    @param[in] capsys Pytest output-capture fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "1301"},
        post_meta={"submitted": True, "job_id": "1302"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)
    for key, value in env.items():
        monkeypatch.setenv(key, value)

    picurv.cancel_run_jobs(SimpleNamespace(run_dir=str(run_dir), stage="post-process", dry_run=False))

    captured = capsys.readouterr()
    assert log_path.read_text(encoding="utf-8").strip() == "1302"
    assert "Canceled Slurm job 1302 for stage(s): post-process" in captured.out


def test_cancel_run_jobs_module_surfaces_scancel_failures(tmp_path, monkeypatch):
    """!
    @brief Test that direct cancel_run_jobs exits when `scancel` fails.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] monkeypatch Pytest monkeypatch fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "1401"},
        post_meta={"submitted": True, "job_id": "1402"},
    )
    env, _ = make_fake_scancel_env(tmp_path)
    env["SCANCEL_EXIT_CODE"] = "4"
    for key, value in env.items():
        monkeypatch.setenv(key, value)

    with pytest.raises(SystemExit) as exc_info:
        picurv.cancel_run_jobs(SimpleNamespace(run_dir=str(run_dir), stage="solve", dry_run=False))

    assert exc_info.value.code == 1


def test_sweep_workflow_module_no_submit_writes_study_artifacts(tmp_path):
    """!
    @brief Test that direct sweep_workflow writes case and scheduler artifacts in no-submit mode.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    picurv = load_picurv_module()
    original_cwd = os.getcwd()

    try:
        os.chdir(tmp_path)
        picurv.sweep_workflow(
            SimpleNamespace(
                study=str(valid / "study.yml"),
                cluster=str(valid / "cluster.yml"),
                no_submit=True,
            )
        )
    finally:
        os.chdir(original_cwd)

    studies_dir = tmp_path / "studies"
    study_dirs = [p for p in studies_dir.iterdir() if p.is_dir()]
    assert len(study_dirs) == 1
    study_dir = study_dirs[0]
    submission = json.loads((study_dir / "scheduler" / "submission.json").read_text(encoding="utf-8"))
    case_index_lines = (study_dir / "scheduler" / "case_index.tsv").read_text(encoding="utf-8").splitlines()

    assert submission["launch_mode"] == "slurm"
    assert submission["no_submit"] is True
    assert submission["solver_array"]["submitted"] is False
    assert submission["post_array"]["submitted"] is False
    assert len(case_index_lines) >= 1
    assert (study_dir / "scheduler" / "solver_array.sbatch").is_file()
    assert (study_dir / "scheduler" / "post_array.sbatch").is_file()
    assert (study_dir / "scheduler" / "metrics_aggregate.sbatch").is_file()
    portable_study = yaml.safe_load((study_dir / "study.yml").read_text(encoding="utf-8"))
    assert (study_dir / "study.source.yml").is_file()
    assert portable_study["base_configs"] == {
        "case": "base_configs/case.yml",
        "solver": "base_configs/solver.yml",
        "monitor": "base_configs/monitor.yml",
        "post": "base_configs/post.yml",
    }
    for relative_path in portable_study["base_configs"].values():
        assert (study_dir / relative_path).is_file()


def test_sweep_no_submit_writes_array_stdout_stderr_to_scheduler_dir(tmp_path):
    """!
    @brief Test that Slurm array scripts keep scheduler stdout/stderr under scheduler/.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    cluster_override = tmp_path / "cluster_tmp_ntasks4.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 4",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher: \"srun\"",
                "  launcher_args: []",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )

    result = run_picurv(
        [
            "sweep",
            "--study",
            str(valid / "study.yml"),
            "--cluster",
            str(cluster_override),
            "--no-submit",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0

    studies_dir = tmp_path / "studies"
    study_dirs = [p for p in studies_dir.iterdir() if p.is_dir()]
    assert len(study_dirs) == 1
    study_dir = study_dirs[0]

    solver_script = (study_dir / "scheduler" / "solver_array.sbatch").read_text(encoding="utf-8")
    assert f"#SBATCH --output={study_dir / 'scheduler' / 'solver_%A_%a.out'}" in solver_script
    assert f"#SBATCH --error={study_dir / 'scheduler' / 'solver_%A_%a.err'}" in solver_script
    assert 'export PICURV_JOB_START_EPOCH=$(date +%s)' in solver_script
    assert "export PICURV_WALLTIME_LIMIT_SECONDS=600" in solver_script

    post_script = (study_dir / "scheduler" / "post_array.sbatch").read_text(encoding="utf-8")
    assert "#SBATCH --nodes=1" in post_script
    assert "#SBATCH --ntasks-per-node=4" in post_script
    assert f"#SBATCH --output={study_dir / 'scheduler' / 'post_%A_%a.out'}" in post_script
    assert f"#SBATCH --error={study_dir / 'scheduler' / 'post_%A_%a.err'}" in post_script
    assert "PICURV_JOB_START_EPOCH" not in post_script
    assert "srun -n 4 " in post_script
    # Each member's post plans its steps at launch under the run's lock wrapper.
    assert '"$RUN_DIR/scheduler/post_lock_wrapper.py"' in post_script
    assert '--post-recipe "$RUN_DIR/config/post.yml"' in post_script
    for member in (study_dir / "cases").iterdir():
        assert (member / "scheduler" / "post_lock_wrapper.py").is_file()
        assert "step_list_file = " in next((member / "config" / "post-recipes").glob("*/post.run")).read_text()

    sample_control = next((study_dir / "cases").glob("*/config/*.control"))
    sample_control_text = sample_control.read_text(encoding="utf-8")
    assert "-walltime_guard_enabled true" in sample_control_text
    assert "-walltime_guard_warmup_steps 10" in sample_control_text

    assert (study_dir / "logs").is_dir()


def test_sweep_no_submit_uses_cluster_ranks_for_mpirun_post(tmp_path):
    """!
    @brief Test that sweep-generated post array scripts use all configured cluster tasks.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    cluster_override = tmp_path / "cluster_tmp_mpirun_ntasks2.yml"
    cluster_override.write_text(
        "\n".join(
            [
                "scheduler:",
                "  type: slurm",
                "",
                "resources:",
                "  account: \"test_account\"",
                "  partition: \"compute\"",
                "  nodes: 1",
                "  ntasks_per_node: 2",
                "  mem: \"4G\"",
                "  time: \"00:10:00\"",
                "",
                "notifications:",
                "  mail_user: null",
                "  mail_type: null",
                "",
                "execution:",
                "  module_setup:",
                "    - \"module purge\"",
                "  launcher: \"mpirun\"",
                "  launcher_args:",
                "    - --bind-to",
                "    - none",
                "    - -np",
                "    - \"2\"",
                "  sbatch_passthrough: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )

    result = run_picurv(
        [
            "sweep",
            "--study",
            str(valid / "study.yml"),
            "--cluster",
            str(cluster_override),
            "--no-submit",
        ],
        cwd=tmp_path,
    )
    assert result.returncode == 0, result.stderr

    study_dir = next((tmp_path / "studies").iterdir())
    post_script = (study_dir / "scheduler" / "post_array.sbatch").read_text(encoding="utf-8")
    assert "#SBATCH --nodes=1" in post_script
    assert "#SBATCH --ntasks-per-node=2" in post_script
    assert "mpirun --bind-to none -np 2 " in post_script



def test_dry_run_local_post_uses_requested_rank_with_launcher_override(tmp_path):
    """!
    @brief Test that local post dry-run rewrites launcher size flags to the requested rank count.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(
        [
            "run",
            "--solve",
            "--post-process",
            "--case",
            str(valid / "case.yml"),
            "--solver",
            str(valid / "solver.yml"),
            "--monitor",
            str(valid / "monitor.yml"),
            "--post",
            str(valid / "post.yml"),
            "--num-procs",
            "4",
            "--dry-run",
            "--format",
            "json",
        ],
        env={"PICURV_MPI_LAUNCHER": "mpirun --from-env -np 8"},
    )
    assert result.returncode == 0, result.stderr

    payload = json.loads(result.stdout)
    assert payload["stages"]["solve"]["launch_command"][:2] == ["mpirun", "--from-env"]
    assert payload["stages"]["post-process"]["num_procs_effective"] == 4
    assert "mpirun --from-env -n 4" in payload["stages"]["post-process"]["launch_command_string"]
    assert "-np 8" not in payload["stages"]["post-process"]["launch_command_string"]

def test_markdown_link_checker_passes():
    """!
    @brief Test that markdown link checker passes.
    """
    checker = REPO_ROOT / "tests" / "tooling" / "check_markdown_links.py"
    result = subprocess.run(
        [sys.executable, str(checker)],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0


def _statistics_monitor_cfg(**overrides):
    """!
    @brief Build a valid field_statistics monitor block, with optional overrides.
    @param[in] overrides Window keys to replace in the single default window.
    @return Value returned by `_statistics_monitor_cfg()`.
    """
    window = {
        "name": "production",
        "start_time": 50.0,
        "end_time": 250.0,
        "weighting": "physical_time",
        "step_cadence": 1,
        "fields": [
            {"field": "Ucat", "moments": ["first", "second"]},
            {"field": "P", "moments": ["first", "second"]},
        ],
        "covariances": [["Ucat", "P"]],
    }
    for key, value in overrides.items():
        if value is _ABSENT:
            window.pop(key, None)
        else:
            window[key] = value
    return {"field_statistics": {"enabled": True, "windows": [window]}}


#: Sentinel meaning "remove this key" in `_statistics_monitor_cfg()`.
_ABSENT = object()

_NO_PARTICLES_CASE = {"models": {"physics": {"particles": {"count": 0}}},
                      "properties": {"scaling": {"length_ref": 1.0, "velocity_ref": 1.0}}}


def test_field_statistics_eligible_fields_match_the_c_catalog():
    """!
    @brief Every statistics-eligible field must still exist in the C typed catalog.

    @details The Python table is a curated subset chosen for what is meaningful to
             average, not a mirror of the catalog, but each entry still has to name a
             real field with the component count Python assumes. Parsing the C source
             is what keeps the two from drifting apart silently.
    """
    picurv = load_picurv_module()

    catalog_text = (REPO_ROOT / "src" / "field_catalog.c").read_text(encoding="utf-8")
    entries = dict(
        (name, int(dof))
        for name, dof in re.findall(
            r'FIELD_ENTRY\(\s*FIELD_ID_[A-Z_0-9]+\s*,\s*"([A-Za-z_0-9]+)"\s*,'
            r'\s*(?:NULL|"[^"]*")\s*,\s*(?:NULL|"[^"]*")\s*,\s*(\d+)\s*,',
            catalog_text,
        )
    )
    assert entries, "failed to parse any FIELD_ENTRY from src/field_catalog.c"

    for name, spec in picurv.STATISTICS_ELIGIBLE_FIELDS.items():
        assert name in entries, f"statistics field '{name}' is not in the C field catalog"
        assert entries[name] == spec["components"], (
            f"statistics field '{name}' has {entries[name]} components in the C catalog "
            f"but {spec['components']} in picurv.STATISTICS_ELIGIBLE_FIELDS"
        )


def _statistics_option_family(name):
    """!
    @brief Reduce an emitted statistics option to the family the ingress audit declares.
    @details The audit collapses every substituted value of a constructed name to `%`.
             The fields and covariances of windows and ensembles share one parser whose
             names substitute the kind as well as the index, so those families carry
             two; the rest substitute the index alone.
    @param[in] name Emitted option name.
    @return Declared family the name belongs to.
    """
    shared = re.match(r"^-field_statistics_(?:window|ensemble)_\d+_(field|covariance)(.*)$", name)
    if shared:
        return re.sub(r"_\d+", "_%", f"-field_statistics_%_%_{shared.group(1)}{shared.group(2)}")
    return re.sub(r"_\d+", "_%", name)


def test_field_statistics_control_emission_matches_option_families():
    """!
    @brief Emitted control lines must match the families declared to the ingress audit.
    """
    picurv = load_picurv_module()

    manifest = json.loads(
        (REPO_ROOT / "tests" / "tooling" / "audit_ingress_manifest.json").read_text(encoding="utf-8")
    )
    literals = set(manifest["known_petsc_options"])
    families = set(manifest["known_petsc_option_families"])

    lines = picurv.resolve_field_statistics_flags(_statistics_monitor_cfg(), _NO_PARTICLES_CASE)
    assert lines, "an enabled configuration must emit control lines"
    for line in lines:
        name = line.split()[0]
        canonical = _statistics_option_family(name)
        assert name in literals or canonical in families, (
            f"emitted option '{name}' is neither a declared literal nor a declared family"
        )


def test_field_statistics_open_window_omits_end_time():
    """!
    @brief An open-ended window must omit the end-time option rather than send a sentinel.
    """
    picurv = load_picurv_module()

    lines = picurv.resolve_field_statistics_flags(
        _statistics_monitor_cfg(end_time=_ABSENT), _NO_PARTICLES_CASE
    )
    assert not any("_end_time" in line for line in lines)
    assert any(line.startswith("-field_statistics_window_0_start_time") for line in lines)


def test_field_statistics_disabled_emits_nothing():
    """!
    @brief A disabled or absent block must emit no control lines at all.
    """
    picurv = load_picurv_module()

    cfg = _statistics_monitor_cfg()
    cfg["field_statistics"]["enabled"] = False
    assert picurv.resolve_field_statistics_flags(cfg, _NO_PARTICLES_CASE) == []
    assert picurv.resolve_field_statistics_flags({}, _NO_PARTICLES_CASE) == []


@pytest.mark.parametrize(
    "overrides, fragment",
    [
        ({"start_time": 300.0}, "must be greater than"),
        ({"step_cadence": _ABSENT}, "exactly one of"),
        ({"time_cadence": 0.5}, "exactly one of"),
        ({"step_cadence": 0}, "positive integer"),
        ({"weighting": "inverse_variance"}, "weighting"),
        ({"fields": []}, "non-empty list"),
        ({"fields": [{"field": "Ucat", "moments": []}]}, "non-empty"),
        ({"fields": [{"field": "Ucat", "moments": ["third"]}]}, "unknown"),
        ({"fields": [{"field": "Nonexistent", "moments": ["first"]}]}, "cannot be accumulated"),
        ({"fields": [{"field": "Ucont", "moments": ["first"]}]}, "cannot be accumulated"),
        ({"covariances": [["Ucat", "Ucat"]]}, "pairs a field with itself"),
        ({"fields": [{"field": "Nvert", "moments": ["first"]}]}, "It is named 'CellType'"),
        ({"covariances": [["Ucat", "Nvert"]]}, "It is named 'CellType'"),
        ({"covariances": [["Ucat", "CellType"]]}, "in 'fields' as well"),
        ({"covariances": [["Ucat", "P"], ["P", "Ucat"]]}, "more than once"),
        ({"name": ""}, "non-empty 'name'"),
    ],
)
def test_field_statistics_validation_rejects(overrides, fragment):
    """!
    @brief Each documented validation rule must reject with a message naming the cause.
    @param[in] overrides Window keys to replace.
    @param[in] fragment Text the resulting message must contain.
    """
    picurv = load_picurv_module()

    with pytest.raises(ValueError) as excinfo:
        picurv.normalize_field_statistics_config(_statistics_monitor_cfg(**overrides), _NO_PARTICLES_CASE)
    assert fragment in str(excinfo.value)


def test_field_statistics_rejects_duplicate_window_names():
    """!
    @brief Two windows sharing a name cannot be told apart in a checkpoint.
    """
    picurv = load_picurv_module()

    cfg = _statistics_monitor_cfg()
    cfg["field_statistics"]["windows"].append(dict(cfg["field_statistics"]["windows"][0]))
    with pytest.raises(ValueError, match="defined more than once"):
        picurv.normalize_field_statistics_config(cfg, _NO_PARTICLES_CASE)


def test_field_statistics_rejects_field_whose_subsystem_is_off():
    """!
    @brief A field whose subsystem is disabled is rejected before the run starts.
    """
    picurv = load_picurv_module()

    cfg = _statistics_monitor_cfg(
        fields=[{"field": "Ucat", "moments": ["first"]}, {"field": "Psi", "moments": ["first"]}],
        covariances=[],
    )
    with pytest.raises(ValueError, match="requires the 'particles' subsystem"):
        picurv.normalize_field_statistics_config(cfg, _NO_PARTICLES_CASE)

    # The same configuration is accepted once particles are present.
    with_particles = {"models": {"physics": {"particles": {"count": 100}}}}
    resolved = picurv.normalize_field_statistics_config(cfg, with_particles)
    assert [entry["field"] for entry in resolved["windows"][0]["fields"]] == ["Ucat", "Psi"]


def test_field_statistics_always_keeps_the_first_moment():
    """!
    @brief A second moment is centered against the mean, so the mean is always kept.
    """
    picurv = load_picurv_module()

    cfg = _statistics_monitor_cfg(
        fields=[{"field": "Ucat", "moments": ["second"]}], covariances=[]
    )
    resolved = picurv.normalize_field_statistics_config(cfg, _NO_PARTICLES_CASE)
    assert resolved["windows"][0]["fields"][0]["moments"] == ["first", "second"]


def test_post_field_statistics_recipe_emission():
    """!
    @brief A post recipe names windows and emits the keys the C pipeline reads.
    """
    picurv = load_picurv_module()

    post_cfg = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {
            "windows": ["production", "spinup"],
            "source_step": 10,
            "outputs": ["mean", "tke"],
            "formats": ["vtk", "csv"],
        },
    }
    config = picurv.build_post_recipe_config(post_cfg)
    assert config["field_statistics_windows"] == "production,spinup"
    assert config["field_statistics_outputs"] == "mean,tke"
    assert config["field_statistics_formats"] == "vtk,csv"
    assert config["field_statistics_source_step"] == 10


def test_post_field_statistics_omits_absent_source_step():
    """!
    @brief An omitted source step lets each processed step derive from its own bundle.
    """
    picurv = load_picurv_module()

    post_cfg = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["production"]},
    }
    config = picurv.build_post_recipe_config(post_cfg)
    assert "field_statistics_source_step" not in config
    assert config["field_statistics_outputs"] == "mean,reynolds_stress,rms,tke,flux"
    # VTK alone is the default; the convergence history is opt-in.
    assert config["field_statistics_formats"] == "vtk"


def test_post_field_statistics_completion_families_cover_every_window():
    """!
    @brief Each window and format must be its own completion family.

    @details Without this, a step whose Eulerian file exists but whose statistics file
             does not would be counted complete, and `--continue` would never derive it.
    """
    picurv = load_picurv_module()

    post_cfg = {
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["production", "spinup"], "formats": ["vtk", "csv"]},
    }
    artifacts = picurv.get_post_field_statistics_artifacts(post_cfg, "/run")
    kinds = [kind for kind, _, _ in artifacts]
    assert kinds.count("vtk") == 2 and kinds.count("csv") == 2
    assert any(path.endswith("Field_statistics_production") for kind, path, _ in artifacts if kind == "vtk")
    assert any(path.endswith("Field_statistics_spinup.csv") for kind, path, _ in artifacts if kind == "csv")


def test_post_field_statistics_predicate_tracks_statistics_only_recipes():
    """!
    @brief A recipe with only field statistics must still register as requesting work.
    """
    picurv = load_picurv_module()

    assert picurv._post_requests_field_statistics({"field_statistics": {"windows": ["production"]}})
    assert not picurv._post_requests_field_statistics({})
    # A malformed block is reported by validation, not by the predicate.
    assert not picurv._post_requests_field_statistics({"field_statistics": {"windows": []}})


def test_post_without_field_statistics_emits_no_keys():
    """!
    @brief A recipe that does not request statistics must not activate the stage.
    """
    picurv = load_picurv_module()

    post_cfg = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
    }
    config = picurv.build_post_recipe_config(post_cfg)
    assert not any(key.startswith("field_statistics") for key in config)


@pytest.mark.parametrize(
    "block, fragment",
    [
        ({}, "non-empty list of window names"),
        ({"ensembles": []}, "non-empty list of window names"),
        ({"windows": ["  "]}, "non-empty window names"),
        ({"windows": ["p", "p"]}, "more than once"),
        ({"windows": ["p"], "source_step": -1}, "non-negative integer"),
        ({"windows": ["p"], "outputs": []}, "non-empty list"),
        ({"windows": ["p"], "outputs": ["skewness"]}, "unknown outputs"),
        ({"windows": ["p"], "outputs": ["tke", "tke"]}, "duplicate"),
        ({"windows": ["p"], "formats": ["hdf5"]}, "unknown formats"),
        ({"windows": ["p"], "formats": []}, "non-empty list"),
    ],
)
def test_post_field_statistics_validation_rejects(block, fragment):
    """!
    @brief Each recipe-level rule rejects with a message naming the cause.
    @param[in] block Field-statistics block under test.
    @param[in] fragment Text the message must contain.
    """
    picurv = load_picurv_module()

    with pytest.raises(ValueError) as excinfo:
        picurv.normalize_post_field_statistics_config({"field_statistics": block})
    assert fragment in str(excinfo.value)


_ENSEMBLE_BLOCK = {
    "ensembles": [
        {"name": "fdf", "source": "particles",
         "fields": [{"field": "Psi", "moments": ["second"]}, {"field": "velocity", "moments": ["first"]}],
         "covariances": [["velocity", "Psi"]]},
        {"name": "plane", "source": "eulerian", "fields": [{"field": "Ucat", "moments": ["second"]}]},
    ],
    "homogeneous": ["k", "i"],
    "formats": ["vtk", "csv"],
}


def test_post_statistics_ensembles_emit_the_window_option_families():
    """!
    @brief Recipe ensembles reach the post-processor as the window families under the ensemble kind.

    @details The post-processor forwards each `field_statistics_ensemble_*` line to the
             options database, where the run-window parser reads it, so every emitted
             key must belong to a family the ingress audit declares.
    """
    picurv = load_picurv_module()

    post_cfg = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": _ENSEMBLE_BLOCK,
    }
    config = picurv.build_post_recipe_config(post_cfg)
    assert config["field_statistics_windows"] == ""
    assert config["field_statistics_homogeneous"] == "i,k"
    assert config["field_statistics_ensemble_count"] == 2
    assert config["field_statistics_ensemble_0_source"] == "particles"
    assert config["field_statistics_ensemble_0_field_0_moments"] == "first,second"
    assert config["field_statistics_ensemble_0_covariance_0"] == "velocity,Psi"
    assert config["field_statistics_ensemble_1_field_0_name"] == "Ucat"

    manifest = json.loads(
        (REPO_ROOT / "tests" / "tooling" / "audit_ingress_manifest.json").read_text(encoding="utf-8")
    )
    families = set(manifest["known_petsc_option_families"])
    literals = set(manifest["known_petsc_options"])
    for key in config:
        if not key.startswith("field_statistics_ensemble_"):
            continue
        name = "-" + key
        assert name in literals or _statistics_option_family(name) in families, (
            f"ensemble key '{key}' reaches no declared option family"
        )


def test_post_statistics_ensembles_are_always_expected_outputs():
    """!
    @brief Ensemble outputs and profiles are completion families every processed step must produce.
    """
    picurv = load_picurv_module()

    post_cfg = {"io": {"output_directory": "viz", "output_filename_prefix": "Field"},
                "field_statistics": _ENSEMBLE_BLOCK}
    artifacts = picurv.get_post_field_statistics_artifacts(post_cfg, "/run")
    assert ("vtk", "/run/viz/Field_statistics_fdf", None) in [
        (kind, path.replace(os.sep, "/"), window) for kind, path, window in artifacts]
    profiles = [path for kind, path, window in artifacts if kind == "profile" and window is None]
    assert any(path.endswith("Field_profile_plane") for path in profiles)
    # An ensemble has no convergence history to append to.
    assert not [path for kind, path, _ in artifacts if kind == "csv"]
    assert picurv._post_requests_field_statistics(post_cfg)


@pytest.mark.parametrize(
    "block, fragment",
    [
        ({"ensembles": [{"name": "e", "source": "lagrangian", "fields": [{"field": "Psi", "moments": ["first"]}]}]},
         "'source' must be one of"),
        ({"ensembles": [{"name": "e", "source": "particles", "fields": [{"field": "Ucat", "moments": ["first"]}]}]},
         "cannot be accumulated"),
        ({"ensembles": [{"name": "e", "source": "eulerian", "fields": [{"field": "P", "moments": ["first"]}]}],
          "formats": ["csv"]}, "needs 'homogeneous'"),
        ({"ensembles": [{"name": "p", "source": "eulerian", "fields": [{"field": "P", "moments": ["first"]}]}],
          "windows": ["p"]}, "name of a requested window"),
        ({"ensembles": [{"name": "e", "source": "eulerian", "fields": [{"field": "P", "moments": ["first"]}]}],
          "homogeneous": ["x"]}, "distinct axes"),
    ],
)
def test_post_statistics_ensemble_validation_rejects(block, fragment):
    """!
    @brief Each ensemble rule rejects with a message naming the cause.
    @param[in] block Field-statistics block under test.
    @param[in] fragment Text the message must contain.
    """
    picurv = load_picurv_module()

    with pytest.raises(ValueError) as excinfo:
        picurv.normalize_post_field_statistics_config({"field_statistics": block})
    assert fragment in str(excinfo.value)


def test_statistics_particle_fields_match_the_c_scatter_targets():
    """!
    @brief Each particle field an ensemble may name scatters, in C, to the field Python assumes.
    """
    picurv = load_picurv_module()

    catalog_text = (REPO_ROOT / "src" / "particle_field_catalog.c").read_text(encoding="utf-8")
    for name, spec in picurv.STATISTICS_PARTICLE_FIELDS.items():
        entry = re.search(r'PARTICLE_FIELD_ENTRY\(\s*PARTICLE_FIELD_ID_\w+\s*,\s*"' + re.escape(name)
                          + r'".*?\),\s*(?=PARTICLE_FIELD_ENTRY|\})', catalog_text, re.S)
        assert entry, f"particle field '{name}' is not in the C particle catalog"
        text = entry.group(0)
        assert "PARTICLE_FIELD_CAPABILITY_EULERIAN_SCATTER" in text, f"'{name}' does not scatter in C"
        target = picurv.STATISTICS_ELIGIBLE_FIELDS.get(spec["target"]) or {"components": 3}
        assert f"FIELD_ID_{spec['target'].upper()}" in text, f"'{name}' scatters elsewhere in C"
        assert f"\n                         {spec['components']}, PETSC_REAL" in text
        assert target["components"] == spec["components"]


def _statistics_monitor_with_windows(*specs):
    """!
    @brief Build a monitor config whose windows carry the given moment sets.
    @param[in] specs (name, moments, covariances) tuples.
    @return Value returned by `_statistics_monitor_with_windows()`.
    """
    windows = []
    for name, moments, covariances in specs:
        windows.append({
            "name": name,
            "start_time": 0.0,
            "weighting": "physical_time",
            "step_cadence": 1,
            "fields": [{"field": "Ucat", "moments": list(moments)},
                       {"field": "P", "moments": list(moments)}],
            "covariances": [list(pair) for pair in covariances],
        })
    return {"field_statistics": {"enabled": True, "windows": windows}}


def _post_validation_errors(post_cfg, monitor_cfg, tmp_path, capsys):
    """!
    @brief Run the real post validator and return the messages it reported.
    @param[in] post_cfg Post configuration under test.
    @param[in] monitor_cfg Monitor configuration supplying window definitions.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    @return Captured stderr text.
    """
    picurv = load_picurv_module()

    path = str(tmp_path / "post.yml")
    with pytest.raises(SystemExit):
        picurv.validate_post_config(post_cfg, path, monitor_cfg)
    return capsys.readouterr().err


def _monitor_with_output_cadence(cadence):
    """!
    @brief Build a minimal monitor config carrying only a checkpoint cadence.
    @param[in] cadence Value for io.data_output_frequency.
    @return Value returned by `_monitor_with_output_cadence()`.
    """
    return {"io": {"data_output_frequency": cadence}}


def _post_with_window(start_step, end_step, step_interval):
    """!
    @brief Build a minimal valid post config with the given step window.
    @param[in] start_step First requested step.
    @param[in] end_step Last requested step.
    @param[in] step_interval Stride between requested steps.
    @return Value returned by `_post_with_window()`.
    """
    return {
        "run_control": {"start_step": start_step, "end_step": end_step,
                        "step_interval": step_interval},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
    }


def test_post_validation_rejects_step_interval_off_checkpoint_cadence(tmp_path, capsys):
    """!
    @brief A stride finer than the checkpoint cadence names steps that were never written.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    """
    errors = _post_validation_errors(
        _post_with_window(0, 1000, 1), _monitor_with_output_cadence(100), tmp_path, capsys)
    assert "'run_control.step_interval' is 1" in errors
    assert "not a multiple of 'io.data_output_frequency' (100)" in errors
    # The message must name a value that would work, not only the problem.
    assert "Use 100" in errors


@pytest.mark.parametrize("start,end,interval", [(100, 100, 1), (105, 105, 1), (100, 101, 2)])
def test_post_validation_accepts_single_checkpoint(tmp_path, start, end, interval):
    """!
    @brief A selection containing one checkpoint has no stride to align with output cadence.
    @param[in] tmp_path Temporary recipe directory.
    @param[in] start First selected checkpoint.
    @param[in] end Inclusive selection bound.
    @param[in] interval Positive stride selecting only the first checkpoint.
    """
    picurv = load_picurv_module()
    picurv.validate_post_config(_post_with_window(start, end, interval),
                               str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))


@pytest.mark.parametrize("interval", [0, -1])
@pytest.mark.parametrize("legacy", [False, True])
def test_post_validation_rejects_nonpositive_interval(tmp_path, capsys, interval, legacy):
    """!
    @brief Canonical and legacy interval keys must reject a non-advancing loop.
    @param[in] tmp_path Temporary recipe directory.
    @param[in] capsys Captured validation diagnostics.
    @param[in] interval Invalid interval.
    @param[in] legacy Whether to use the legacy timeStep alias.
    """
    post = _post_with_window(100, 100, interval)
    if legacy:
        post["run_control"]["timeStep"] = post["run_control"].pop("step_interval")
    errors = _post_validation_errors(post, _monitor_with_output_cadence(100), tmp_path, capsys)
    assert "must be positive" in errors
    picurv = load_picurv_module()
    with pytest.raises(ValueError, match="must be positive"):
        picurv.resolve_post_requested_window(post)


def test_post_validation_accepts_step_interval_matching_cadence(tmp_path):
    """!
    @brief A stride that is a multiple of the cadence resolves to real checkpoints.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()

    for interval in (100, 200, 500):
        picurv.validate_post_config(
            _post_with_window(0, 1000, interval), str(tmp_path / "post.yml"),
            _monitor_with_output_cadence(100))


def test_post_validation_warns_but_allows_start_step_off_cadence(tmp_path, capsys):
    """!
    @brief An off-cadence start may be the run's own first step, which is committed off cadence.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    """
    picurv = load_picurv_module()

    picurv.validate_post_config(
        _post_with_window(150, 1000, 100), str(tmp_path / "post.yml"),
        _monitor_with_output_cadence(100))
    captured = capsys.readouterr().err
    assert "[WARNING]" in captured
    assert "'run_control.start_step' is 150" in captured


def test_post_validation_warns_that_output_directory_is_ignored(tmp_path, capsys):
    """!
    @brief Setting io.output_directory warns, since recipes differing only in it share a home.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    """
    picurv = load_picurv_module()

    recipe = _post_with_window(0, 1000, 100)
    recipe.setdefault("io", {})["output_directory"] = "viz"
    picurv.validate_post_config(recipe, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))
    assert "'io.output_directory' is ignored" in capsys.readouterr().err

    del recipe["io"]["output_directory"]
    picurv.validate_post_config(recipe, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))
    assert "output_directory" not in capsys.readouterr().err


def test_post_validation_skips_cadence_check_when_it_cannot_apply(tmp_path):
    """!
    @brief No monitor, no cadence, or a disabled cadence leaves the stride unchecked.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()

    post = _post_with_window(0, 1000, 7)
    # No monitor to compare against.
    picurv.validate_post_config(post, str(tmp_path / "post.yml"))
    # A monitor that configures no cadence at all.
    picurv.validate_post_config(post, str(tmp_path / "post.yml"), {"io": {}})
    # A disabled cadence commits only the initial and final states.
    picurv.validate_post_config(post, str(tmp_path / "post.yml"),
                                _monitor_with_output_cadence(0))


def test_shipped_post_recipes_align_with_their_monitor_cadence():
    """!
    @brief Every shipped case bundle names steps its own monitor cadence commits.
    """
    picurv = load_picurv_module()

    contract = json.loads(
        (REPO_ROOT / "tests" / "tooling" / "starter_content_contract.json").read_text()
    )
    checked = 0
    for bundle in contract.get("case_bundles", []):
        post_path = REPO_ROOT / bundle["post"]
        monitor_path = REPO_ROOT / bundle["monitor"]
        if not post_path.is_file() or not monitor_path.is_file():
            continue
        errors, warnings = picurv.check_post_checkpoint_cadence_alignment(
            yaml.safe_load(post_path.read_text()),
            yaml.safe_load(monitor_path.read_text()),
            str(post_path), str(monitor_path))
        assert not errors, (bundle["post"], errors)
        assert not warnings, (bundle["post"], warnings)
        checked += 1
    assert checked >= 5, f"expected several shipped bundles to check, saw {checked}"


def test_post_validation_rejects_window_that_yields_no_output(tmp_path, capsys):
    """!
    @brief A recipe whose outputs resolve to nothing must fail validation.

    @details The check spans both files: post.yml names the outputs, monitor.yml
             decides whether the window accumulated the state they need. Without it the
             run writes an empty artifact that resume tracking counts as a done step.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    """
    picurv = load_picurv_module()

    monitor = _statistics_monitor_with_windows(("means_only", ["first"], []))
    post = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["means_only"], "outputs": ["tke", "rms"]},
    }
    assert "produce no field for window 'means_only'" in _post_validation_errors(
        post, monitor, tmp_path, capsys)

    # The same request passes once the window keeps second moments.
    monitor = _statistics_monitor_with_windows(("means_only", ["first", "second"], []))
    picurv.validate_post_config(post, str(tmp_path / "post.yml"), monitor)


def test_post_validation_rejects_unknown_window(tmp_path, capsys):
    """!
    @brief Naming a window the monitor never defines fails with the known set listed.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    """
    monitor = _statistics_monitor_with_windows(("production", ["first", "second"], []))
    post = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["typo"], "outputs": ["mean"]},
    }
    assert "not defined in the monitor configuration" in _post_validation_errors(
        post, monitor, tmp_path, capsys)


def test_post_validation_allows_mixed_windows(tmp_path):
    """!
    @brief One window yielding a kind is enough; others may legitimately skip it.
    @param[in] tmp_path Pytest temporary-directory fixture.
    """
    picurv = load_picurv_module()

    monitor = _statistics_monitor_with_windows(
        ("means_only", ["first"], []),
        ("full", ["first", "second"], [["Ucat", "P"]]),
    )
    post = {
        "run_control": {"start_step": 0, "end_step": 10, "step_interval": 1},
        "io": {"output_directory": "viz", "output_filename_prefix": "Field"},
        "field_statistics": {"windows": ["means_only", "full"],
                             "outputs": ["mean", "tke", "flux"]},
    }
    picurv.validate_post_config(post, str(tmp_path / "post.yml"), monitor)


def test_generator_destination_keys_are_rejected(tmp_path):
    """!
    @brief A generator may not choose where its output goes.

    @details Destinations belong to PICurv: the published asset carries the payload,
             its preview, and its validation record. Accepting these keys let a
             configuration file create a competing output directory outside the store.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    case_cfg = yaml.safe_load((valid / "case.yml").read_text(encoding="utf-8"))
    (tmp_path / "grid.cfg").write_text("[box]\nncells_i = 2\n", encoding="utf-8")
    case_cfg["grid"] = {
        "mode": "grid_gen",
        "generator": {
            "config_file": "grid.cfg",
            "grid_type": "box",
            "output_file": "config/grid.generated.picgrid",
            "vts_file": "somewhere/else.vts",
        },
    }
    case_path = tmp_path / "case_destinations.yml"
    case_path.write_text(yaml.safe_dump(case_cfg, sort_keys=False), encoding="utf-8")

    result = run_picurv(
        ["validate", "--case", str(case_path), "--solver", str(valid / "solver.yml"),
         "--monitor", str(valid / "monitor.yml")],
        cwd=tmp_path,
    )

    assert result.returncode != 0
    assert "grid.generator.output_file" in result.stderr
    assert "grid.generator.vts_file" in result.stderr
    assert "PICurv chooses where generated artifacts go" in result.stderr


def _branch_restart_fixture(tmp_path, picurv):
    """!
    @brief Build a source run with a committed step-5 bundle and a branch's configs.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] picurv Loaded conductor module.
    @return Tuple of (case_cfg, solver_cfg, monitor_cfg, source_run_dir, new_run_dir).
    """
    valid = FIXTURES / "valid"
    case_cfg = picurv.read_yaml_file(str(valid / "case.yml"))
    solver_cfg = picurv.read_yaml_file(str(valid / "solver.yml"))
    monitor_cfg = picurv.read_yaml_file(str(valid / "monitor.yml"))

    source_run_dir = tmp_path / "old_run"
    (source_run_dir / "config").mkdir(parents=True)
    source_output = source_run_dir / "output"
    source_output.mkdir(parents=True)
    write_eulerian_checkpoint(source_output, 5, include_particles=True)
    picurv.write_yaml_file(
        str(source_run_dir / "config" / "monitor.yml"),
        {"io": {"directories": {"output": "output", "restart": "restart"}}},
    )
    (source_run_dir / "manifest.json").write_text(
        json.dumps({"artifact_type": "run", "run_id": "old_run_20260101-000000"}) + "\n",
        encoding="utf-8",
    )
    case_cfg["run_control"]["start_step"] = 5
    new_run_dir = tmp_path / "new_run"
    new_run_dir.mkdir()
    return case_cfg, solver_cfg, monitor_cfg, source_run_dir, new_run_dir


def test_branching_records_the_parent_run_in_the_resolved_lineage(tmp_path):
    """!
    @brief --restart-from returns lineage naming the parent's recorded id and step.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg, source, new_run = _branch_restart_fixture(tmp_path, picurv)
    args = SimpleNamespace(restart_from=str(source), continue_run=False, run_dir=None)

    _resolved, is_continue, lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(new_run)
    )

    assert not is_continue
    assert lineage["relationship"] == "branch"
    assert lineage["parent_run_id"] == "old_run_20260101-000000"
    assert lineage["checkpoint_step"] == 5
    assert lineage["requested_source"] == str(source)


def test_in_place_continuation_reports_no_branch_lineage(tmp_path):
    """!
    @brief --continue resumes one run, so it never records a parent it branched from.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg, source, _new_run = _branch_restart_fixture(tmp_path, picurv)
    picurv.write_yaml_file(str(source / "config" / "monitor.yml"), monitor_cfg)
    picurv.write_yaml_file(str(source / "config" / "case.yml"), case_cfg)
    args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(source))

    _resolved, is_continue, lineage = picurv.resolve_restart_source(
        args, case_cfg, solver_cfg, monitor_cfg, str(source)
    )

    assert is_continue
    assert lineage is None


def test_branching_requires_a_statistics_decision_when_windows_are_enabled(tmp_path):
    """!
    @brief With field statistics on, a branch must say what happens to the parent's windows.

    @details Neither answer is safe to guess: resetting silently reports a shorter
             average than the user expects, and carrying averages two trajectories
             together. With statistics off there is nothing to decide, so no flag is
             required.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg, source, new_run = _branch_restart_fixture(tmp_path, picurv)
    monitor_cfg["field_statistics"] = {
        "enabled": True,
        "windows": [{
            "name": "production", "start_time": 0.0, "weighting": "sample",
            "step_cadence": 1, "fields": [{"field": "Ucat", "moments": ["first"]}],
        }],
    }
    unstated = SimpleNamespace(restart_from=str(source), continue_run=False, run_dir=None)

    with pytest.raises(ValueError, match="must state what happens to the parent's accumulated"):
        picurv.resolve_restart_source(unstated, case_cfg, solver_cfg, monitor_cfg, str(new_run))

    stated = SimpleNamespace(
        restart_from=str(source), continue_run=False, run_dir=None, statistics_state="carry"
    )
    _resolved, _is_continue, lineage = picurv.resolve_restart_source(
        stated, case_cfg, solver_cfg, monitor_cfg, str(new_run)
    )
    assert lineage["statistics_state"] == "carry"

    # Statistics disabled: there are no windows to decide about, so the flag stays optional.
    monitor_cfg["field_statistics"] = {"enabled": False}
    shutil.rmtree(new_run / "restart", ignore_errors=True)
    _resolved, _is_continue, lineage = picurv.resolve_restart_source(
        unstated, case_cfg, solver_cfg, monitor_cfg, str(new_run)
    )
    assert lineage["statistics_state"] == "reset"


def test_carrying_statistics_stages_the_restart_bundle_without_restored_fields(tmp_path):
    """!
    @brief Carried windows are read from the source checkpoint even when no field is.

    @details An analytical Eulerian source restores no fields on a branch, so the
             restart bundle used to be skipped; the solver then failed at start-up
             reading the carried windows from an empty restart directory.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg, source, new_run = _branch_restart_fixture(tmp_path, picurv)
    solver_cfg["operation_mode"] = {"eulerian_field_source": "analytical", "analytical_type": "TGV3D"}
    monitor_cfg["field_statistics"] = {
        "enabled": True,
        "windows": [{
            "name": "production", "start_time": 0.0, "weighting": "sample",
            "step_cadence": 1, "fields": [{"field": "Ucat", "moments": ["first"]}],
        }],
    }
    assert not picurv.needs_restart_source(case_cfg, solver_cfg)

    reset = SimpleNamespace(restart_from=str(source), continue_run=False, run_dir=None,
                            statistics_state="reset")
    resolved, _is_continue, _lineage = picurv.resolve_restart_source(
        reset, case_cfg, solver_cfg, monitor_cfg, str(new_run)
    )
    assert resolved is None

    carry = SimpleNamespace(restart_from=str(source), continue_run=False, run_dir=None,
                            statistics_state="carry")
    resolved, _is_continue, lineage = picurv.resolve_restart_source(
        carry, case_cfg, solver_cfg, monitor_cfg, str(new_run)
    )
    assert resolved is not None
    assert lineage["statistics_state"] == "carry"


def test_analytical_continue_stages_the_checkpoint_its_windows_live_in(tmp_path):
    """!
    @brief --continue of an analytical flow stages the checkpoint when it carries statistics windows.

    @details The flow restores no fields, so the bundle used to be skipped and the solver's
             continuation check then found no checkpoint. Resetting the windows, or having
             none, leaves nothing to read and stages nothing.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg, solver_cfg, monitor_cfg, source, _new_run = _branch_restart_fixture(tmp_path, picurv)
    solver_cfg["operation_mode"] = {"eulerian_field_source": "analytical", "analytical_type": "TGV3D"}
    # Particles in a checkpoint are always continued, so a case with them stages it regardless.
    case_cfg["models"]["physics"].pop("particles", None)
    (source / "config").mkdir(exist_ok=True)
    picurv.write_yaml_file(str(source / "config" / "case.yml"), case_cfg)
    windows = {"enabled": True, "windows": [{
        "name": "production", "start_time": 0.0, "weighting": "sample",
        "step_cadence": 1, "fields": [{"field": "Ucat", "moments": ["first"]}]}]}
    assert not picurv.needs_restart_source(case_cfg, solver_cfg)

    for statistics, state, staged in ((windows, None, True), (windows, "carry", True),
                                      (windows, "reset", False), ({"enabled": False}, None, False)):
        monitor_cfg["field_statistics"] = statistics
        args = SimpleNamespace(restart_from=None, continue_run=True, run_dir=str(source),
                               statistics_state=state)
        resolved, is_continue, _lineage = picurv.resolve_restart_source(
            args, case_cfg, solver_cfg, monitor_cfg, str(source), materialize=False)
        assert is_continue
        assert (resolved is not None) is staged, (statistics, state)


def test_storage_projection_lists_the_fields_the_catalogs_checkpoint():
    """!
    @brief The projection's field tables are the checkpointed entries of the two C field catalogs.
    @details Fails when a field gains or loses `*_CAPABILITY_CHECKPOINT`, changes its component
             count, or becomes conditional on another subsystem, without the projection following.
    @return None.
    """
    picurv = load_picurv_module()
    root = Path(__file__).resolve().parents[1]
    eulerian = {}
    text = re.sub(r"/\*.*?\*/", "", (root / "src/field_catalog.c").read_text(encoding="utf-8"), flags=re.S)
    for entry in re.split(r"\bFIELD_ENTRY\(", text)[1:]:
        if "FIELD_CAPABILITY_CHECKPOINT" not in entry:
            continue
        name = re.match(r'\s*\w+,\s*"(\w+)"', entry).group(1)
        dof = int(re.search(r",\s*(\d+),\s*FIELD_DM_", entry).group(1))
        needs = set(re.findall(r"FIELD_AVAILABILITY_(\w+)", entry)) - {"ALWAYS", "FINEST_LEVEL"}
        eulerian[name] = (dof, needs.pop() if needs else None)
    assert eulerian == {name: (dof, needs) for name, dof, needs in picurv.CHECKPOINT_EULERIAN_FIELDS}
    text = (root / "src/particle_field_catalog.c").read_text(encoding="utf-8")
    particle = {}
    for entry in re.split(r"\bPARTICLE_FIELD_ENTRY\(", text)[1:]:
        if "PARTICLE_FIELD_CAPABILITY_CHECKPOINT" in entry:
            particle[re.match(r'\s*\w+,\s*"(\w+)"', entry).group(1)] = int(
                re.search(r",\s*(\d+),\s*PETSC_(?:REAL|INT)", entry).group(1))
    assert particle == picurv.CHECKPOINT_PARTICLE_FIELDS
    text = (root / "src/postprocessor.c").read_text(encoding="utf-8")
    written = re.findall(r"field_vec = user->(\w+); num_components = (\d+);", text)
    assert {name.lower(): int(dof) for name, dof in written} == picurv.POST_VTS_FIELD_COMPONENTS


def test_storage_projection_counts_bundles_and_window_payloads():
    """!
    @brief Bundle sizes and counts follow the run's fields, windows, cadence and boundary checkpoints.
    @details The fixed sizes were measured: an 8-cell cube without particles writes 136000 bytes of
             values per bundle with one mean-velocity window. The Psi window is 27 values per point:
             six occupancies, three means (5), second moments (7), covariances (6) and the
             occupied-state mean of the velocity (3).
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["run_control"].update(start_step=0, total_steps=10)
    case_cfg["models"]["physics"] = {}
    case_cfg["grid"] = {"mode": "programmatic_c", "programmatic_settings": {
        "im": 8, "jm": 8, "km": 8, "xMins": 0.0, "xMaxs": 1.0, "yMins": 0.0, "yMaxs": 1.0,
        "zMins": 0.0, "zMaxs": 1.0, "rxs": 1.0, "rys": 1.0, "rzs": 1.0, "cgrids": 0}}
    window = {"name": "w", "start_time": 0.0, "weighting": "sample", "step_cadence": 1,
              "fields": [{"field": "Ucat", "moments": ["first"]}]}
    monitor_cfg = {"io": {"data_output_frequency": 4},
                   "field_statistics": {"enabled": True, "windows": [window]}}

    project = functools.partial(picurv.project_run_storage, case_cfg, monitor_cfg, "case.yml")
    first = project()
    assert (first["bundle_bytes"], first["bundles"]) == (136000, 4)  # steps 0, 4, 8 and the final 10
    assert first["total_bytes"] == 4 * 136000 and not first["injects_particles"]
    assert project(continuing=True)["bundles"] == 3
    monitor_cfg["io"].update(write_initial_checkpoint=False, write_final_checkpoint=False)
    assert project()["bundles"] == 2
    case_cfg["run_control"].update(start_step=6, total_steps=2)
    assert project()["bundles"] == 1  # step 8 only
    normalized = {"fields": [{"field": "Ucat", "moments": ["first", "second"]},
                             {"field": "Psi", "moments": ["first", "second"]},
                             {"field": "P", "moments": ["first"]}],
                  "covariances": [["Ucat", "Psi"], ["P", "Ucat"]]}
    assert picurv._window_checkpoint_components(normalized) == 6 + 5 + 7 + 6 + 3


def test_storage_projection_matches_written_vtk_frames():
    """!
    @brief The projected frame is the values the postprocessor writes, with and without particles.
    @details The sizes were measured on an 8-cell cube: 46656 bytes of values in the `.vts` and 29392
             in the `.vtp` with 1000 particles thinned by 3 (334 written), and 34992 in the `.vts` of
             a run without particles, where the writer skips `Psi_nodal`. `position` is listed but
             written once, as the points.
    @return None.
    """
    picurv = load_picurv_module()
    case_cfg = yaml.safe_load((FIXTURES / "valid" / "case.yml").read_text(encoding="utf-8"))
    case_cfg["run_control"].update(start_step=0, total_steps=4)
    case_cfg["grid"] = {"mode": "programmatic_c", "programmatic_settings": {
        "im": 8, "jm": 8, "km": 8, "xMins": 0.0, "xMaxs": 1.0, "yMins": 0.0, "yMaxs": 1.0,
        "zMins": 0.0, "zMaxs": 1.0, "rxs": 1.0, "rys": 1.0, "rzs": 1.0, "cgrids": 0}}
    case_cfg["models"]["physics"] = {"particles": {"count": 1000, "init_mode": "PointSource"}}
    monitor_cfg = {"io": {"data_output_frequency": 2}}
    post_cfg = {"run_control": {"start_step": 0, "end_step": 4, "step_interval": 2},
                "io": {"eulerian_fields": ["Ucat_nodal", "P_nodal", "Psi_nodal"], "output_particles": True,
                       "particle_fields": ["position", "velocity", "pid", "CellID"],
                       "particle_subsampling_frequency": 3}}
    index_bytes = 2 * 334 * picurv.runtime_petsc_index_bytes()
    projection = picurv.project_run_storage(case_cfg, monitor_cfg, "case.yml", post_cfg)
    assert projection["frames"] == 3
    assert projection["frame_bytes"] == 46656 + (29392 - 2 * 334 * 4) + index_bytes
    case_cfg["models"]["physics"] = {}
    post_cfg["io"].update(eulerian_fields=["Ucat_nodal", "Psi_nodal"], output_particles=False)
    assert picurv.project_run_storage(case_cfg, monitor_cfg, "case.yml", post_cfg)["frame_bytes"] == 34992


def test_storage_projection_warns_against_the_quota():
    """!
    @brief The summary covers one run or a sweep, and only a total above the quota warns.
    @return None.
    """
    picurv = load_picurv_module()
    gib = 1024 ** 3
    one = {"bundle_bytes": gib, "bundles": 3, "frame_bytes": 0, "frames": 0, "total_bytes": 3 * gib,
           "injects_particles": False, "statistics_files": False}
    assert picurv.parse_storage_size("1.5G") == 3 * gib // 2
    for bad in ("5", "0G", "-1T", "5 TB", 500):
        with pytest.raises(ValueError, match="expected a size"):
            picurv.parse_storage_size(bad)
    cluster = {"resources": {"scratch_quota": "4G"}}
    summary, warning = picurv.describe_storage_projection([one], cluster)
    assert "3.0 GiB - 3 checkpoint(s) of 1.0 GiB" in summary and warning is None
    summary, warning = picurv.describe_storage_projection([one, one, None], cluster)
    assert "6.0 GiB over 2 case(s)" in summary and "1 case(s) of unknown grid size" in summary
    assert "exceeds resources.scratch_quota (4G)" in warning
    assert picurv.describe_storage_projection([one, one], {"resources": {}})[1] is None
    assert "unknown" in picurv.describe_storage_projection([None], cluster)[0]


def test_cluster_config_checks_the_scratch_quota(tmp_path, capsys):
    """!
    @brief `resources.scratch_quota` is accepted as a size and refused otherwise, before staging.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    @return None.
    """
    picurv = load_picurv_module()
    cluster = yaml.safe_load((Path(__file__).resolve().parents[1] / "config" / "schedulers" /
                              "slurm_default.yml").read_text(encoding="utf-8"))
    cluster["resources"]["scratch_quota"] = "5T"
    picurv.validate_cluster_config(cluster, "cluster.yml")
    cluster["resources"]["scratch_quota"] = "lots"
    with pytest.raises(SystemExit):
        picurv.validate_cluster_config(cluster, "cluster.yml")
    assert "resources.scratch_quota: expected a size" in capsys.readouterr().err


def test_post_msd_requires_point_source_seeding(tmp_path, capsys):
    """!
    @brief MSD is measured from the configured point source, so other seeding is refused.

    With `Volume` or `Surface` seeding the point source is unset - the coordinate origin -
    and the statistic would report distance from the origin. A case without particles
    writes nothing and is accepted.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    @return None.
    """
    picurv = load_picurv_module()
    post_cfg = _post_with_window(0, 100, 100)
    post_cfg["statistics_pipeline"] = {"tasks": [{"task": "msd"}]}
    monitor_cfg = _monitor_with_output_cadence(100)

    def case(count, init_mode):
        """!
        @brief A minimal case carrying only the particle block.
        @param[in] count Particle count.
        @param[in] init_mode Particle seeding mode.
        @return Case mapping.
        """
        return {"models": {"physics": {"particles": {"count": count, "init_mode": init_mode}}}}

    with pytest.raises(SystemExit):
        picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), monitor_cfg,
                                    case(1000, "Volume"))
    assert "requires init_mode: PointSource" in capsys.readouterr().err

    picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), monitor_cfg,
                                case(1000, "PointSource"))
    picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), monitor_cfg,
                                case(0, "Surface"))


def test_post_refuses_cell_centred_qcrit_output(tmp_path, capsys):
    """!
    @brief Qcrit is cell-centred, so it must reach a .vts through nodal_average.

    Written directly as point data it sat half a cell from the node the file assigned it.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    @return None.
    """
    picurv = load_picurv_module()
    post_cfg = _post_with_window(0, 100, 100)
    post_cfg["eulerian_pipeline"] = [{"task": "q_criterion"}]
    post_cfg["io"]["eulerian_fields"] = ["Qcrit"]
    with pytest.raises(SystemExit):
        picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))
    assert "Qcrit_nodal" in capsys.readouterr().err

    post_cfg["eulerian_pipeline"].append(
        {"task": "nodal_average", "input_field": "Qcrit", "output_field": "Qcrit_nodal"})
    post_cfg["io"]["eulerian_fields"] = ["Qcrit_nodal"]
    picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))


@pytest.mark.parametrize("field", ["Ucat", "P", "Psi"])
def test_post_refuses_every_cell_centred_eulerian_output(tmp_path, capsys, field):
    """!
    @brief Every nodal_average input is cell-centred, and the writer skips it without one.

    The temporal mixing layer recipe listed Ucat and P and wrote coordinates only.
    @param[in] tmp_path Pytest temporary-directory fixture.
    @param[in] capsys Pytest capture fixture.
    @param[in] field Cell-centred field name.
    @return None.
    """
    picurv = load_picurv_module()
    post_cfg = _post_with_window(0, 100, 100)
    post_cfg["io"]["eulerian_fields"] = [field]
    with pytest.raises(SystemExit):
        picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))
    assert f"{field}_nodal" in capsys.readouterr().err
    post_cfg["eulerian_pipeline"] = [{"task": "nodal_average", "input_field": field, "output_field": f"{field}_nodal"}]
    post_cfg["io"]["eulerian_fields"] = [f"{field}_nodal"]
    picurv.validate_post_config(post_cfg, str(tmp_path / "post.yml"), _monitor_with_output_cadence(100))


def test_monitor_function_lists_translate_renamed_poisson_functions(tmp_path, capsys):
    """!
    @brief Test that monitor.yml function lists follow the Poisson rewrite's renames.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    @param[in] capsys Pytest capture fixture supplied to the function.
    """
    picurv = load_picurv_module()
    monitor_cfg = {
        "logging": {"verbosity": "INFO", "enabled_functions": ["FlowSolver", "Projection", "VolumeFlux"]},
        "profiling": {"timestep_output": {"mode": "selected",
                                          "functions": ["PoissonSolver_MG", "PoissonSolver_Multigrid", "ComputeRHS"]}},
    }
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    picurv.prepare_monitor_files(str(run_dir), "demo", monitor_cfg, {"Monitor": "monitor.yml"})

    whitelist, profile = (
        [line for line in (run_dir / "config" / name).read_text(encoding="utf-8").splitlines()
         if line and not line.startswith("#")]
        for name in ("whitelist.run", "profile.run")
    )
    assert whitelist == ["FlowSolver", "ProjectVelocity"]
    assert profile == ["PoissonSolver_Multigrid", "ComputeRHS"]
    err = capsys.readouterr().err
    assert "'Projection' was renamed to 'ProjectVelocity'" in err
    assert "'VolumeFlux' no longer exists" in err

    with pytest.raises(ValueError, match="no longer exist"):
        picurv.resolve_profiling_config(
            {"profiling": {"timestep_output": {"mode": "selected", "functions": ["FullyBlocked"]}}})


def test_restart_continuation_check_runs_one_rank_and_reports_the_simulator_reason(monkeypatch, tmp_path):
    """!
    @brief Staging asks the simulator, on one rank, whether carried windows can continue.
    @details A pass returns None; a refusal returns the simulator's own reason rather than
             PETSc's generic error class.
    @param[in] monkeypatch Pytest fixture for patching the command runner.
    @param[in] tmp_path Staged run directory.
    @return None.
    """
    picurv = load_picurv_module()
    commands = []
    outcome = {"returncode": 0, "stderr": ""}
    monkeypatch.delenv("PICURV_MPI_LAUNCHER", raising=False)
    monkeypatch.setenv("MPI_LAUNCHER", "mpiexec -n 8")

    def run(command, run_dir, timeout=None):
        """!
        @brief Record the command and answer as the simulator would.
        @param[in] command Launched command.
        @param[in] run_dir Working directory.
        @param[in] timeout Limit staging passes; a hung launch raises as subprocess.run would.
        @return Simulated completed process.
        """
        commands.append((command, run_dir))
        assert timeout == picurv.RESTART_CHECK_TIMEOUT_SECONDS
        if outcome.get("hang"):
            raise subprocess.TimeoutExpired(command, timeout)
        return subprocess.CompletedProcess(command, outcome["returncode"], "", outcome["stderr"])

    monkeypatch.setattr(picurv, "_run_captured_command", run)
    assert picurv.check_restart_continuation("simulator", ["-control_file", "run.control"], str(tmp_path)) is None
    command, run_dir = commands[-1]
    assert command == ["mpiexec", "-n", "1", "simulator", "-control_file", "run.control",
                       "-restart_check_only", "true"]
    assert run_dir == str(tmp_path)

    outcome.update(returncode=75, stderr=(
        "[0]PETSC ERROR: --------------------- Error Message ---------\n"
        "[0]PETSC ERROR: Arguments are incompatible\n"
        "[0]PETSC ERROR: Statistics window 'w' was defined differently in the checkpoint: mask changed.\n"))
    assert picurv.check_restart_continuation("simulator", [], str(tmp_path)) == (
        "Statistics window 'w' was defined differently in the checkpoint: mask changed.")

    # A launch that never returns (MPI initialisation stuck on a login node) is reported
    # as a refusal naming the limit, so staging undoes itself instead of waiting forever.
    outcome.update(hang=True)
    refusal = picurv.check_restart_continuation("simulator", [], str(tmp_path))
    assert f"did not finish within {picurv.RESTART_CHECK_TIMEOUT_SECONDS} s" in refusal
    assert "shared-memory-only transport" in refusal


def test_refused_continuation_staging_is_undone(tmp_path):
    """!
    @brief A refused continuation restores the run records staging rewrote, drops its revision,
           and removes the restart checkpoint it materialized, keeping earlier ones.
    @param[in] tmp_path Existing run directory.
    @return None.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    (run_dir / "config").mkdir(parents=True)
    (run_dir / "config" / "active.json").write_text('{"revision": "initial"}', encoding="utf-8")
    (run_dir / "manifest.json").write_text("original", encoding="utf-8")
    checkpoints = run_dir / "inputs" / "restart" / "checkpoints"
    (checkpoints / "step_000000000010").mkdir(parents=True)
    saved = picurv.capture_continuation_records(str(run_dir), str(run_dir / "inputs" / "restart"))
    (checkpoints / "step_000000000020" / "eulerian").mkdir(parents=True)
    revision = (run_dir / "config" / "history" / "r1" / "bin")
    revision.mkdir(parents=True)
    (revision / "simulator").write_text("pinned", encoding="utf-8")
    (run_dir / "config" / "active.json").write_text('{"revision": "r1"}', encoding="utf-8")
    (run_dir / "manifest.json").write_text("restaged", encoding="utf-8")
    (run_dir / "inputs" / "assets.lock.yml").write_text("new", encoding="utf-8")

    picurv.restore_continuation_records(str(run_dir), saved, "r1")
    assert (run_dir / "config" / "active.json").read_text(encoding="utf-8") == '{"revision": "initial"}'
    assert (run_dir / "manifest.json").read_text(encoding="utf-8") == "original"
    assert not (run_dir / "inputs" / "assets.lock.yml").exists()
    assert not (run_dir / "config" / "history" / "r1").exists()
    assert sorted(path.name for path in checkpoints.iterdir()) == ["step_000000000010"]


def test_restart_grid_inputs_warn_only_on_a_geometric_change(tmp_path, capsys):
    """!
    @brief A restart whose grid inputs match its source is silent; a changed grid is named.
    @details The rank layout is not geometry, so changing it must not warn.
    @param[in] tmp_path Run directories.
    @param[in] capsys Pytest fixture capturing the warning.
    @return None.
    """
    picurv = load_picurv_module()
    case = {"grid": {"mode": "programmatic_c", "da_processors_x": 2,
                     "programmatic_settings": {"im": 8, "jm": 8, "km": 8}},
            "properties": {"scaling": {"length_ref": 1.0}}}
    source = picurv.restart_grid_inputs(str(tmp_path), case)
    relaid = {**case, "grid": {**case["grid"], "da_processors_x": 4}}
    assert picurv.warn_on_restart_grid_change(source, picurv.restart_grid_inputs(str(tmp_path), relaid)) == []
    assert capsys.readouterr().err == ""
    refined = {**case, "grid": {**case["grid"], "programmatic_settings": {"im": 8, "jm": 8, "km": 16}}}
    assert picurv.warn_on_restart_grid_change(source, picurv.restart_grid_inputs(str(tmp_path), refined)) == ["grid"]
    assert "grid inputs differ from the source run's (grid)" in capsys.readouterr().err


def test_unknown_post_stage_is_a_usage_error_not_a_traceback(tmp_path):
    """!
    @brief An unknown `--only` stage is refused at dispatch, before the run directory is touched.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    result = run_picurv(["run", "--post-process", "--run-dir", str(tmp_path), "--post", "post.yml",
                         "--only", "bogus"], cwd=tmp_path)
    assert result.returncode == 2
    assert "ERROR CLI_USAGE_INVALID" in result.stderr
    assert "unknown post stage(s) ['bogus']" in result.stderr
    assert "Traceback" not in result.stderr
    assert "picurv run --help" in result.stderr
    assert list(tmp_path.iterdir()) == []


def test_post_process_without_run_dir_is_a_usage_error(tmp_path):
    """!
    @brief A post-only run without `--run-dir` is a structured usage error with exit code 2.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    result = run_picurv(["run", "--post-process", "--post", "post.yml"], cwd=tmp_path)
    assert result.returncode == 2
    assert "--post-process requires --run-dir when not used with --solve." in result.stderr


def test_continue_without_run_dir_is_refused_before_validation(tmp_path):
    """!
    @brief `--continue` without `--run-dir` is a usage error raised before any config is read.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    result = run_picurv(["run", "--solve", "--continue", "--case", "missing.yml", "--solver", "missing.yml",
                         "--monitor", "missing.yml"], cwd=tmp_path)
    assert result.returncode == 2
    assert "--continue --run-dir <run_dir>" in result.stderr
    assert "Validating configuration files" not in result.stdout
    validate = run_picurv(["validate", "--continue"], cwd=tmp_path)
    assert validate.returncode == 2
    assert "--continue --run-dir <run_dir>" in validate.stderr


def test_make_options_before_double_dash_name_the_double_dash_form(tmp_path):
    """!
    @brief A make option given to `picurv build` is reported by build, with the `--` form.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    result = run_picurv(["build", "-j8"], cwd=tmp_path)
    assert result.returncode == 2
    assert "usage: picurv build" in result.stderr
    assert "pass make options after '--', as in 'picurv build -- -j8'" in result.stderr


def test_double_dash_is_dropped_before_make_arguments(monkeypatch):
    """!
    @brief `picurv build -- -j8 all` forwards `-j8 all` to make, without the separator.
    @param[in] monkeypatch Pytest monkeypatch fixture.
    """
    sys.path.insert(0, str(REPO_ROOT))
    import picurv_cli.main as entry
    dispatched = []
    monkeypatch.setattr(entry, "dispatch_command", dispatched.append)
    monkeypatch.setattr(sys, "argv", ["picurv", "build", "--", "-j8", "all"])
    entry.main()
    assert dispatched[0].make_args == ["-j8", "all"]


def test_rebuild_command_names_the_build_each_executable_needs():
    """!
    @brief The 64-bit pair is rebuilt with INDEX_BITS=64 and its own PETSc; the 32-bit pair plainly.
    """
    picurv = load_picurv_module()
    assert picurv.rebuild_command("simulator", {}) == "picurv build"
    assert picurv.rebuild_command(
        "simulator64", {"petsc": {"dir": "/opt/petsc", "arch": "arch-int64"}}
    ) == "picurv build INDEX_BITS=64 PETSC_DIR=/opt/petsc PETSC_ARCH=arch-int64"
    assert picurv.rebuild_command("postprocessor64", {"petsc": {"dir": "/opt/petsc-int64", "arch": ""}}) == (
        "picurv build INDEX_BITS=64 PETSC_DIR=/opt/petsc-int64")


def test_binary_identity_carries_the_conductors_development_version(tmp_path):
    """!
    @brief A stamp and a version line with `.dev<N>` give the conductor's build id; older ones still parse.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    binary = tmp_path / "simulator"
    binary.write_bytes(b"\x7fELF-not-really\0PICURV_BUILD:1.2.3.dev7 0123456789abcdef0123 false\0"
                       b"PICURV_PETSC_BUILD:petsc 3.20.3 optimized arch-x /opt/petsc\0")
    binary.chmod(0o755)
    identity = picurv.read_binary_build_identity(str(binary))
    assert identity["build_id"] == "1.2.3.dev7+g0123456789ab"
    assert identity["release_version"] == "1.2.3"
    assert identity["version_line"].startswith("simulator 1.2.3.dev7+g0123456789ab\n")
    for line, version in (("simulator 1.2.3.dev7+gabc.dirty", "1.2.3.dev7"), ("simulator 1.2.3+gabc", "1.2.3")):
        match = picurv._BINARY_VERSION_PATTERN.match(line)
        assert match.group("version") == version and match.group("release") == "1.2.3"


def test_staged_run_summary_reports_planned_steps_not_steps_run(tmp_path):
    """!
    @brief A `--no-submit` solve stage is reported as staged, with the steps it plans to run.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    valid = FIXTURES / "valid"
    result = run_picurv(["run", "--solve", "--case", str(valid / "case.yml"), "--solver", str(valid / "solver.yml"),
                         "--monitor", str(valid / "monitor.yml"), "--no-submit"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "  Stages staged   : solve" in result.stdout
    assert "  Steps planned   :" in result.stdout
    assert "Steps run" not in result.stdout
    assert "[SUCCESS] Staged local solve stage; run it with 'picurv submit --run-dir runs/" in result.stdout


def test_post_only_manifest_keeps_the_runs_solve_history(tmp_path):
    """!
    @brief A post-only pass over a solved run keeps the solve it records and the solver rank count.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    solved = picurv.build_run_manifest(str(run_dir), "run", num_procs=4, post_num_procs=4,
                                       stages_requested={"solve": True, "post_process": False},
                                       stages_completed=["solve"])
    (run_dir / "manifest.json").write_text(json.dumps(solved), encoding="utf-8")
    posted = picurv.build_run_manifest(str(run_dir), "run", num_procs=2, post_num_procs=2,
                                       stages_requested={"solve": False, "post_process": True},
                                       stages_completed=["post-process"])
    assert posted["stages_requested"] == {"solve": True, "post_process": True}
    assert posted["stages_completed_or_submitted"] == ["solve", "post-process"]
    assert posted["solver_num_procs"] == 4 and posted["post_num_procs"] == 2
    assert posted["components"]["checkpoints"]["state"] == "planned"


def test_cancel_reports_an_already_ended_job_instead_of_canceling_it(tmp_path):
    """!
    @brief A recorded job Slurm no longer queues is reported with its end state, not "canceled".
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        solve_meta={"submitted": True, "job_id": "911"},
        post_meta={"submitted": True, "job_id": "922"},
    )
    env, log_path = make_fake_scancel_env(tmp_path)
    bin_dir = Path(env["PATH"].split(os.pathsep)[0])
    # squeue lists only 922; sacct says 911 completed.
    write_executable(bin_dir / "squeue", "#!/bin/sh\ncase \"$*\" in *922*) echo RUNNING;; esac\n")
    write_executable(bin_dir / "sacct", "#!/bin/sh\necho COMPLETED\n")
    result = run_picurv(["cancel", "--run-dir", str(run_dir)], cwd=tmp_path, env=env)
    assert result.returncode == 0, result.stderr
    assert "Slurm job 911 for stage(s) solve already ended (COMPLETED); nothing to cancel." in result.stdout
    assert "Canceled Slurm job 922 for stage(s): post-process" in result.stdout
    assert log_path.read_text(encoding="utf-8").split() == ["922"]


def test_submit_stage_all_selects_the_staged_stages_not_yet_submitted(tmp_path):
    """!
    @brief After a submitted solve, `submit` (stage all) picks the post stage staged since.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_staged_run_dir(
        tmp_path,
        launch_mode="local",
        solve_meta={"command": ["fake-solver"], "log_file": "scheduler/solve.log", "submitted": True},
        post_meta={"command": ["fake-post"], "log_file": "scheduler/post.log"},
    )
    result = run_picurv(["submit", "--run-dir", str(run_dir), "--dry-run"], cwd=tmp_path)
    assert result.returncode == 0, result.stderr
    assert "Requested stages    : post-process\n" in result.stdout


def write_csv_summary_logs(run_dir: Path) -> None:
    """!
    @brief Replace a summary run's text logs with the CSV records the solver writes.
    @param[in] run_dir Run directory from `create_summary_run_dir()`.
    """
    picurv = load_picurv_module()
    logs = run_dir / "logs"
    for stale in logs.glob("*.log"):
        stale.unlink()
    metrics = run_dir / picurv.CANONICAL_RUN_PATHS["metrics"]
    (logs / "Continuity_Metrics.csv").write_text(
        "step,block,max_divergence,max_divergence_k,max_divergence_j,max_divergence_i,max_divergence_index,"
        "poisson_source_imbalance,flux_in,flux_out,net_flux,time,physical_time\n"
        "1,0,2.0e-10,3,2,1,17,1.0e-15,0.0,0.0,0.0,0.1,0.1\n"
        "# Continuation from step 1\n"
        "2,0,1.0e-10,4,5,6,99,2.0e-15,1.0,0.5,0.5,0.2,0.2\n",
        encoding="utf-8",
    )
    (logs / "Momentum_Solver_DualTime_Picard_Jameson_RK_History_Block_0.csv").write_text(
        "step,pseudo_iter,dtau,cfl_eff,delta_norm,delta_rel,residual_norm,residual_rel,"
        "trial_ratio,smoothed_ratio,status,dtau_after,cfl_eff_after\n"
        "2,1,1.0e-01,0.5000,1.0e-02,1.0,2.0e-02,1.0,0.7,0.7,rejected,5.0e-02,0.2500\n"
        "2,1,5.0e-02,0.2500,5.0e-03,0.5,1.0e-02,0.5,0.4,0.5,accepted,5.5e-02,0.2750\n",
        encoding="utf-8",
    )
    (logs / "Poisson_Solver_Convergence_History_Block_0.csv").write_text(
        "step,block,iter,unpreconditioned_norm,true_norm,relative_norm\n"
        "2,0,0,1.0e+00,1.0e+00,1.0e+00\n"
        "2,0,7,1.2e-09,1.3e-09,1.3e-09\n",
        encoding="utf-8",
    )
    (logs / "solution_convergence.csv").write_text(
        "step,time,mode,ref,u_abs_l2,u_rel_l2,p_abs_l2,p_rel_l2,mean_speed,spd_ref,spd_abs,spd_rel,"
        "mean_ke,ke_ref,ke_abs,ke_rel\n"
        "2,2.0e-01,steady_deterministic,1,1.0e-03,1.0e-04,2.0e-03,2.0e-04,0.9,0.91,1.0e-02,1.1e-02,"
        "0.4,0.41,1.0e-02,2.4e-02\n",
        encoding="utf-8",
    )
    (logs / "Runtime_Memory.csv").write_text(
        "step,event,process_current_mb_max,process_peak_mb_max,petsc_allocated_mb_max,"
        "petsc_peak_allocated_mb_max,process_change_mb_max,reason,step_wall_s\n"
        "1,Step,10.000,12.000,4.000,5.000,0.000,-,1.500000\n"
        "2,Step,15.000,16.000,6.000,7.000,5.000,-,2.500000\n"
        "2,Final,15.000,16.000,6.000,7.000,0.000,Complete,\n",
        encoding="utf-8",
    )
    (metrics / "search_metrics.csv").write_text(
        "step,time,total_particles,lost,lost_cumulative,migrated,migration_passes,load_imbalance,"
        "exited,exited_cumulative,occupied_cells,particles_per_cell_min,particles_per_cell_mean,"
        "particles_per_cell_max\n"
        "2,0.2,40,1,3,5,2,1.25,2,6,31,0,1.290323e+00,4\n",
        encoding="utf-8",
    )


def test_summarize_reads_the_solver_csv_records(tmp_path):
    """!
    @brief Test the health summary and the plot catalogue read the CSV records.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    run_dir = create_summary_run_dir(tmp_path, include_particle_snapshot=False)
    write_csv_summary_logs(run_dir)

    payload = picurv.build_run_summary_payload(str(run_dir), step=2, snapshot_rows=5, selection_mode="latest")
    assert payload["continuity"]["blocks"][0]["max_divergence_location"] == "([4][5][6] = 99)"
    momentum = payload["momentum"]["blocks"][0]
    assert momentum["status"] == "accepted" and momentum["rejected_count"] == 1
    assert payload["poisson"]["blocks"][0]["iterations"] == 7
    assert payload["particles"]["occupied_cells"] == 31
    assert (payload["particles"]["particles_per_cell_min"], payload["particles"]["particles_per_cell_max"]) == (0, 4)
    assert payload["particles"]["particles_per_cell_mean"] == pytest.approx(1.290323)
    assert payload["particles"]["exited_particles_cumulative"] == 6
    assert payload["memory"]["step_wall_s"] == pytest.approx(2.5)
    assert payload["memory"]["mean_step_wall_s"] == pytest.approx(2.0)
    assert payload["convergence"]["u_rel_l2"] == pytest.approx(1.0e-4)

    records = picurv._collect_summary_plot_records(picurv._build_summary_context(str(run_dir)))
    continuity = [record for record in records if record["source"] == "continuity"]
    # The continuation marker starts a new segment, so a plot does not join the seam.
    assert [record["segment"] for record in continuity] == [0, 1]
    assert any(record["source"] == "particles" and record["values"]["occupied_cells"] == 31 for record in records)


def test_summarize_table_prints_a_csv_record(tmp_path):
    """!
    @brief Test --list-tables, --table with --columns/--last, JSON output, and the unknown-name error.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_particle_snapshot=False)
    write_csv_summary_logs(run_dir)

    listed = run_picurv(["summarize", "--run-dir", str(run_dir), "--list-tables", "--format", "json"], cwd=tmp_path)
    assert listed.returncode == 0, listed.stderr
    tables = {item["table"]: item for item in json.loads(listed.stdout)["available_tables"]}
    assert tables["continuity"]["rows"] == 2 and tables["picard"]["rows"] == 2 and "search" in tables

    shown = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "poisson",
                        "--columns", "iter,true_norm", "--last", "1"], cwd=tmp_path)
    assert shown.returncode == 0, shown.stderr
    lines = [line for line in shown.stdout.splitlines() if line.strip()]
    assert lines[1].split() == ["step", "iter", "true_norm"]
    assert lines[-1].split() == ["2", "7", "1.3e-09"]

    as_json = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "continuity", "--format", "json"], cwd=tmp_path)
    rows = json.loads(as_json.stdout)["rows"]
    assert [row["segment"] for row in rows] == [0, 1]

    unknown = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "bogus"], cwd=tmp_path)
    assert unknown.returncode == 1
    assert "ERROR CFG_INVALID_VALUE" in unknown.stderr and "Known tables" in unknown.stderr
    no_column = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "poisson", "--columns", "nope"], cwd=tmp_path)
    assert no_column.returncode == 1 and "has no column(s) nope" in no_column.stderr
    stray = run_picurv(["summarize", "--run-dir", str(run_dir), "--columns", "a"], cwd=tmp_path)
    assert stray.returncode == 2 and "--columns requires --table" in stray.stderr


def test_summarize_table_reads_an_older_runs_text_log(tmp_path):
    """!
    @brief Test --list-tables and --table take a record's text log when an older run has no CSV.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_particle_snapshot=False)
    write_csv_summary_logs(run_dir)
    logs = run_dir / "logs"
    (logs / "Runtime_Memory.csv").rename(logs / "Runtime_Memory.log")

    listed = run_picurv(["summarize", "--run-dir", str(run_dir), "--list-tables", "--format", "json"], cwd=tmp_path)
    assert listed.returncode == 0, listed.stderr
    tables = {item["table"]: item for item in json.loads(listed.stdout)["available_tables"]}
    assert tables["memory"]["path"].endswith("Runtime_Memory.log") and tables["memory"]["rows"] == 3

    shown = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "memory", "--columns", "step_wall_s"], cwd=tmp_path)
    assert shown.returncode == 0, shown.stderr
    assert "2.500000" in shown.stdout


def test_summarize_table_skips_an_older_runs_text_format_log(tmp_path):
    """!
    @brief A record an older run wrote as a `|`-column text log is not a table to print as CSV.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    run_dir = create_summary_run_dir(tmp_path, include_particle_snapshot=False)
    write_csv_summary_logs(run_dir)
    logs = run_dir / "logs"
    (logs / "Continuity_Metrics.csv").unlink()
    (logs / "Continuity_Metrics.log").write_text(
        "Timestep | Block | Max Divergence | Location | RHS Sum | Flux In | Flux Out | Net Flux\n"
        "1 | 0 | 1.0e-08 | ([1][1][1] = 7) | 0.0 | 1.0 | 1.0 | 0.0\n", encoding="utf-8")

    listed = run_picurv(["summarize", "--run-dir", str(run_dir), "--list-tables", "--format", "json"], cwd=tmp_path)
    assert listed.returncode == 0, listed.stderr
    assert "continuity" not in {item["table"] for item in json.loads(listed.stdout)["available_tables"]}
    shown = run_picurv(["summarize", "--run-dir", str(run_dir), "--table", "continuity"], cwd=tmp_path)
    assert shown.returncode != 0 and "has no file at" in shown.stderr


def test_parse_runtime_memory_csv_and_legacy_text_agree(tmp_path):
    """!
    @brief Test the memory reader takes the CSV record and an older run's text log alike.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    csv_path = tmp_path / "Runtime_Memory.csv"
    csv_path.write_text(
        "step,event,process_current_mb_max,process_peak_mb_max,petsc_allocated_mb_max,"
        "petsc_peak_allocated_mb_max,process_change_mb_max,reason,step_wall_s\n"
        "1,Step,10.000,12.000,4.000,5.000,0.000,-,1.0\n"
        "2,Final,15.000,16.000,6.000,7.000,5.000,Complete,\n",
        encoding="utf-8",
    )
    rows, order, meta = picurv._parse_runtime_memory_log(str(csv_path))
    assert order == [1] and rows[1]["process_peak_mb_max"] == pytest.approx(12.0)
    assert meta["final_reason"] == "Complete" and meta["mean_step_wall_s"] == pytest.approx(1.0)


def test_trace_particles_is_validated_and_passed_to_the_solver(tmp_path):
    """!
    @brief Test logging.trace_particles: sorted distinct IDs reach -picurv_trace_particles; bad values are refused.
    @param[in] tmp_path Pytest temporary-directory fixture supplied to the function.
    """
    picurv = load_picurv_module()
    assert picurv.resolve_traced_particle_ids({"logging": {"trace_particles": [9, 2, 9]}}) == [2, 9]
    assert picurv.resolve_traced_particle_ids({"logging": {}}) == []
    for bad in ([-1], ["a"], [True], 5, list(range(65))):
        with pytest.raises(ValueError):
            picurv.resolve_traced_particle_ids({"logging": {"trace_particles": bad}})

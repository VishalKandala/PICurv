"""!
@file test_repo_consistency.py
@brief Pytest coverage for repository-wide consistency and documentation contracts.
"""

import re
import subprocess
import sys
from pathlib import Path

import yaml


REPO_ROOT = Path(__file__).resolve().parents[1]
PICURV = REPO_ROOT / "picurv_cli" / "picurv"
AUDIT_FUNCTION_DOCS = REPO_ROOT / "tests" / "tooling" / "audit_function_docs.py"
AUDIT_PROFILING_COVERAGE = REPO_ROOT / "tests" / "tooling" / "audit_profiling_coverage.py"
AUDIT_USER_FACING_REPORTING = REPO_ROOT / "tests" / "tooling" / "audit_user_facing_reporting.py"
AUDIT_STARTER_CONTENT = REPO_ROOT / "tests" / "tooling" / "audit_starter_content.py"

EXAMPLE_BUNDLES = [
    {
        "case": "examples/flat_channel/flat_channel.yml",
        "solver": "examples/flat_channel/Imp-MG-Standard.yml",
        "monitor": "examples/flat_channel/Standard_Output.yml",
        "post": "examples/flat_channel/standard_analysis.yml",
    },
    {
        "case": "examples/bent_channel/bent_channel.yml",
        "solver": "examples/bent_channel/Imp-MG-Standard.yml",
        "monitor": "examples/bent_channel/Standard_Output.yml",
        "post": "examples/bent_channel/standard_analysis.yml",
    },
    {
        "case": "examples/brownian_motion/brownian_motion.yml",
        "solver": "examples/brownian_motion/Analytical.yml",
        "monitor": "examples/brownian_motion/Standard_Output.yml",
        "post": "examples/brownian_motion/brownian_analysis.yml",
    },
    {
        "case": "examples/search_robustness/search_robustness_cartesian.yml",
        "solver": "examples/search_robustness/Analytical.yml",
        "monitor": "examples/search_robustness/Search_Robustness_Output.yml",
        "post": "examples/search_robustness/search_robustness_analysis.yml",
    },
    {
        "case": "examples/search_robustness/search_robustness_curvilinear.yml",
        "solver": "examples/search_robustness/Imp-MG-Standard.yml",
        "monitor": "examples/search_robustness/Search_Robustness_Output.yml",
        "post": "examples/search_robustness/search_robustness_analysis.yml",
    },
    {
        "case": "examples/search_robustness/search_robustness_cartesian_uniform.yml",
        "solver": "examples/search_robustness/Analytical.yml",
        "monitor": "examples/search_robustness/Search_Robustness_Output.yml",
        "post": "examples/search_robustness/search_robustness_analysis.yml",
    },
    {
        "case": "examples/search_robustness/search_robustness_curvilinear_uniform.yml",
        "solver": "examples/search_robustness/Analytical.yml",
        "monitor": "examples/search_robustness/Search_Robustness_Output.yml",
        "post": "examples/search_robustness/search_robustness_analysis.yml",
    },
    {
        "case": "examples/interpolation_test/interpolation_test.yml",
        "solver": "examples/interpolation_test/Analytical.yml",
        "monitor": "examples/interpolation_test/Standard_Output.yml",
        "post": "examples/interpolation_test/interpolation_analysis.yml",
    },
    {
        "case": "examples/drift_uniform_flow/drift_uniform_flow.yml",
        "solver": "examples/drift_uniform_flow/Analytical.yml",
        "monitor": "examples/drift_uniform_flow/Standard_Output.yml",
        "post": "examples/drift_uniform_flow/uniform_flow_analysis.yml",
    },
    {
        "case": "examples/drift_diffusivity_gradient/drift_diffusivity_gradient.yml",
        "solver": "examples/drift_diffusivity_gradient/Analytical-Verification-LinearDiffusivity.yml",
        "monitor": "examples/drift_diffusivity_gradient/Standard_Output.yml",
        "post": "examples/drift_diffusivity_gradient/drift_diffusivity_gradient_analysis.yml",
    },
    {
        "case": "examples/master_template/master_case.yml",
        "solver": "examples/master_template/master_solver.yml",
        "monitor": "examples/master_template/master_monitor.yml",
        "post": "examples/master_template/master_postprocessor.yml",
    },
]

STUDY_BUNDLES = [
    {
        "cluster": "examples/flat_channel/slurm_cluster.yml",
        "study": "examples/flat_channel/grid_independence_study.yml",
    },
    {
        "cluster": "examples/bent_channel/slurm_cluster.yml",
        "study": "examples/bent_channel/timestep_sensitivity_study.yml",
    },
    {
        "cluster": "examples/bent_channel/slurm_cluster.yml",
        "study": "examples/interpolation_test/particle_count_study.yml",
    },
    {
        "cluster": "examples/search_robustness/slurm_cluster.yml",
        "study": "examples/search_robustness/search_velocity_study.yml",
    },
    {
        "cluster": "examples/search_robustness/slurm_cluster.yml",
        "study": "examples/search_robustness/search_robustness_cartesian_dt_study.yml",
    },
    {
        "cluster": "examples/search_robustness/slurm_cluster.yml",
        "study": "examples/search_robustness/search_robustness_curvilinear_dt_study.yml",
    },
    {
        "cluster": "examples/master_template/master_cluster.yml",
        "study": "examples/master_template/master_study.yml",
    },
]


def run_picurv(args):
    """!
    @brief Run the `picurv` CLI for repository-consistency checks.
    @param[in] args Command-line style argument list supplied to the function.
    @return Value returned by `run_picurv()`.
    """
    cmd = [sys.executable, str(PICURV)] + list(args)
    return subprocess.run(cmd, cwd=str(REPO_ROOT), text=True, capture_output=True, timeout=60, check=False)


def _read_text(path: Path) -> str:
    """!
    @brief Read one UTF-8 text file used by repository-consistency checks.
    @param[in] path Filesystem path argument passed to `_read_text()`.
    @return Value returned by `_read_text()`.
    """
    return path.read_text(encoding="utf-8")


def test_clean_project_dry_run_preserves_picurv_launcher():
    """!
    @brief Test that `make -n clean-project` preserves the `bin/picurv` launcher.
    """
    result = subprocess.run(
        ["make", "-n", "clean-project"],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )

    assert result.returncode == 0, result.stdout + "\n" + result.stderr
    dry_run_output = result.stdout
    assert "rm -f bin/simulator bin/postprocessor" in dry_run_output
    assert "bin/picurv" not in dry_run_output


def test_all_example_bundles_validate():
    """!
    @brief Test that all example bundles validate.
    """
    for bundle in EXAMPLE_BUNDLES:
        args = ["validate"]
        for role in ("case", "solver", "monitor", "post"):
            args.extend([f"--{role}", str(REPO_ROOT / bundle[role])])

        result = run_picurv(args)
        assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_all_example_study_and_cluster_bundles_validate():
    """!
    @brief Test that all example study and cluster bundles validate.
    """
    for bundle in STUDY_BUNDLES:
        result = run_picurv(
            [
                "validate",
                "--cluster",
                str(REPO_ROOT / bundle["cluster"]),
                "--study",
                str(REPO_ROOT / bundle["study"]),
            ]
        )
        assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_standard_output_profiles_use_quiet_warning_defaults():
    """!
    @brief Test that shipped monitor profiles use the quiet warning-level default.
    """
    monitor_paths = [
        REPO_ROOT / "config" / "monitors" / "Standard_Output.yml",
        REPO_ROOT / "examples" / "flat_channel" / "Standard_Output.yml",
        REPO_ROOT / "examples" / "bent_channel" / "Standard_Output.yml",
        REPO_ROOT / "examples" / "brownian_motion" / "Standard_Output.yml",
        REPO_ROOT / "examples" / "master_template" / "master_monitor.yml",
    ]

    for monitor_path in monitor_paths:
        payload = yaml.safe_load(_read_text(monitor_path))
        logging_cfg = payload.get("logging", {})
        assert str(logging_cfg.get("verbosity", "")).upper() == "WARNING", monitor_path
        assert logging_cfg.get("enabled_functions", []) == [], monitor_path


def test_docs_and_examples_do_not_use_legacy_post_run_control_yaml_keys():
    """!
    @brief Test that docs and examples do not use legacy post run control yaml keys.
    """
    legacy_key_pattern = re.compile(r"(?m)^\s*(startTime|endTime|timeStep):")

    scanned_roots = [
        REPO_ROOT / "docs",
        REPO_ROOT / "examples",
        REPO_ROOT / "tests",
    ]
    matched = []
    for root in scanned_roots:
        for path in root.rglob("*"):
            if path.suffix not in {".md", ".yml"}:
                continue
            if legacy_key_pattern.search(_read_text(path)):
                matched.append(str(path.relative_to(REPO_ROOT)))

    assert matched == [], f"Legacy post YAML keys found in: {matched}"


def test_docs_and_examples_do_not_contain_stale_post_contract_terms():
    """!
    @brief Test that docs and examples do not contain stale post contract terms.
    """
    forbidden_literals = [
        "post.cfg",
        "output/BrownianStats_msd.csv",
        "configured output location",
    ]

    scanned_roots = [
        REPO_ROOT / "docs",
        REPO_ROOT / "examples",
        REPO_ROOT / "tests",
    ]
    hits = []
    for root in scanned_roots:
        for path in root.rglob("*"):
            if path.suffix not in {".md", ".yml"}:
                continue
            text = _read_text(path)
            for literal in forbidden_literals:
                if literal in text:
                    hits.append(f"{path.relative_to(REPO_ROOT)}::{literal}")

    assert hits == [], f"Stale contract terms found: {hits}"


def test_yaml_templates_do_not_use_unquoted_off_for_mode_keys():
    """!
    @brief Test that yaml templates do not use unquoted off for mode keys.
    """
    bare_off_pattern = re.compile(r"(?m)^\s*mode:\s+off\s*(?:#.*)?$")

    scanned_roots = [
        REPO_ROOT / "examples",
        REPO_ROOT / "tests",
    ]
    matched = []
    for root in scanned_roots:
        for path in root.rglob("*.yml"):
            if bare_off_pattern.search(_read_text(path)):
                matched.append(str(path.relative_to(REPO_ROOT)))

    assert matched == [], f"Unquoted YAML 'mode: off' found in: {matched}"


def test_c_and_python_function_docs_pass_repository_audit():
    """!
    @brief Test that C and Python function docs pass the repository audit.
    """
    result = subprocess.run(
        [sys.executable, str(AUDIT_FUNCTION_DOCS)],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_every_eligible_c_function_is_profiled():
    """!
    @brief Test that every non-inline src/ function times itself and closes its timer on each return.
    """
    result = subprocess.run(
        [sys.executable, str(AUDIT_PROFILING_COVERAGE)],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_user_facing_reporting_passes_repository_audit():
    """!
    @brief Test that C/Python reporting remains option-aware and policy-routed.
    """
    result = subprocess.run(
        [sys.executable, str(AUDIT_USER_FACING_REPORTING)],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=60,
        check=False,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_starter_templates_and_configuration_pass_repository_audit():
    """!
    @brief Verify every declared starter template and reusable configuration profile remains usable.
    """
    result = subprocess.run(
        [sys.executable, str(AUDIT_STARTER_CONTENT)],
        cwd=str(REPO_ROOT),
        text=True,
        capture_output=True,
        timeout=180,
        check=False,
    )
    assert result.returncode == 0, result.stdout + "\n" + result.stderr


def test_petsc_array_restore_regressions_stay_fixed():
    """!
    @brief Test that known PETSc array restore leak regressions stay fixed.
    """
    rhs_source = _read_text(REPO_ROOT / "src" / "rhs.c")
    poisson_source = _read_text(REPO_ROOT / "src" / "poisson.c")
    compute_rhs_start = rhs_source.index("PetscErrorCode ComputeRHS")
    projection_start = poisson_source.index("PetscErrorCode ProjectVelocity(UserCtx *user)\n{")
    compute_rhs_end = rhs_source.index("\n}\n", compute_rhs_start)
    projection_end = poisson_source.index("\n}\n", projection_start)
    compute_rhs = rhs_source[compute_rhs_start:compute_rhs_end]
    projection = poisson_source[projection_start:projection_end]

    leaked_rhs_restores = [
        "DMDAVecRestoreArray(fda, user->lCsi, &csi)",
        "DMDAVecRestoreArray(fda, user->lEta, &eta)",
        "DMDAVecRestoreArray(fda, user->lZet, &zet)",
        "DMDAVecRestoreArray(da,  user->lAj,  &aj)",
        "DMDAVecRestoreArray(fda, user->lICsi, &icsi)",
        "DMDAVecRestoreArray(fda, user->lIEta, &ieta)",
        "DMDAVecRestoreArray(fda, user->lIZet, &izet)",
        "DMDAVecRestoreArray(da, user->lIAj, &iaj)",
        "DMDAVecRestoreArray(fda, user->lJCsi, &jcsi)",
        "DMDAVecRestoreArray(fda, user->lJEta, &jeta)",
        "DMDAVecRestoreArray(fda, user->lJZet, &jzet)",
        "DMDAVecRestoreArray(da, user->lJAj, &jaj)",
        "DMDAVecRestoreArray(fda, user->lKCsi, &kcsi)",
        "DMDAVecRestoreArray(fda, user->lKEta, &keta)",
        "DMDAVecRestoreArray(fda, user->lKZet, &kzet)",
        "DMDAVecRestoreArray(da, user->lKAj, &kaj)",
        "DMDAVecRestoreArray(da, user->lP, &p)",
        "DMDAVecRestoreArray(da, user->lCellType, &cell_type)",
    ]

    for restore_call in leaked_rhs_restores:
        assert restore_call not in compute_rhs

    # The projection once borrowed lPhi and restored lP. Every array it borrows must be
    # returned to the vector it came from.
    borrowed = re.findall(r"DMDAVecGetArray(Read)?\(([^,]+), ([^,]+), (?:\(void \*\))?&(\w+)\)", projection)
    assert any(vec.strip() == "user->lPhi" for _, _, vec, _ in borrowed)
    for read, dm, vec, name in borrowed:
        restore = re.compile(
            r"DMDAVecRestoreArray%s\(%s, %s, (?:\(void \*\))?&%s\)" % (read, re.escape(dm), re.escape(vec), name)
        )
        assert restore.search(projection), (dm, vec, name)


def test_changelog_fragments_with_several_bullets_begin_with_a_blank_line():
    """! @brief CI's Doxygen refuses such a fragment otherwise, and older local versions do not. """
    offenders = []
    for path in sorted((REPO_ROOT / "docs" / "changelog.d").glob("*-*.md")):
        lines = path.read_text(encoding="utf-8").splitlines()
        bullets = [line for line in lines if line.startswith(("- ", "* "))]
        if len(bullets) > 1 and lines[0] == bullets[0]:
            offenders.append(path.name)

    assert offenders == []

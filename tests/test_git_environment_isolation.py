"""Git-based tests must not act on a repository named by an inherited GIT_DIR (#45).

A pre-push hook runs the test suite with GIT_DIR (and, from a linked worktree, an
absolute path) in its environment. Each case runs a file of git-fixture tests under
pytest with such an environment pointed at a sentinel repository, then checks that the
sentinel's commits, tags, index and config are exactly as before.
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE_TESTS = "tests/test_repo_file_enumeration.py"


def _git(root, *args):
    """!
    @brief Runs one git command in a repository and returns its output.
    @param root Repository directory passed to `git -C`.
    @param args Git subcommand and arguments.
    @return The command's standard output.
    """
    return subprocess.run(["git", "-C", str(root), *args], check=True,
                          capture_output=True, text=True).stdout


def _sentinel_state(root):
    """!
    @brief Captures everything a stray git command in a fixture would change.
    @param root Sentinel repository directory.
    @return Mapping of refs listing, config text and index bytes.
    """
    return {
        "refs": _git(root, "for-each-ref"),
        "config": (root / ".git" / "config").read_text(),
        "index": (root / ".git" / "index").read_bytes(),
    }


@pytest.fixture
def sentinel(tmp_path):
    """!
    @brief Builds a one-commit sentinel repository for the inherited environment to name.
    @param tmp_path Pytest temporary directory.
    @return Path of the sentinel repository.
    """
    root = tmp_path / "sentinel"
    root.mkdir()
    _git(root, "init", "-q")
    _git(root, "config", "user.email", "sentinel@example.com")
    _git(root, "config", "user.name", "Sentinel")
    (root / "kept.txt").write_text("sentinel\n")
    _git(root, "add", "kept.txt")
    _git(root, "commit", "-q", "-m", "sentinel")
    return root


@pytest.mark.parametrize("variables", [
    ("GIT_DIR",),                                      # a hook in a plain checkout, made absolute
    ("GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE"),    # the full set a linked worktree exports
], ids=["git-dir", "git-dir-work-tree-index"])
def test_fixture_tests_leave_an_inherited_repository_untouched(sentinel, variables):
    """!
    @brief Tests that git-fixture tests run with an inherited GIT_DIR leave that repository untouched.
    @param sentinel Repository the inherited variables point at.
    @param variables Names of the repository-local variables set for the run.
    """
    values = {"GIT_DIR": str(sentinel / ".git"), "GIT_WORK_TREE": str(sentinel),
              "GIT_INDEX_FILE": str(sentinel / ".git" / "index")}
    env = dict(os.environ, **{name: values[name] for name in variables})
    before = _sentinel_state(sentinel)

    result = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                             FIXTURE_TESTS], cwd=REPO_ROOT, env=env,
                            capture_output=True, text=True)

    assert _sentinel_state(sentinel) == before, result.stdout[-2000:]
    assert result.returncode == 0, result.stdout[-2000:]


def test_no_repository_local_git_variable_reaches_the_tests():
    """!
    @brief Tests that the suite itself runs with none of git's repository-local variables set.
    """
    local = set(subprocess.run(["git", "rev-parse", "--local-env-vars"], check=True,
                               capture_output=True, text=True).stdout.split())
    assert not local & set(os.environ)

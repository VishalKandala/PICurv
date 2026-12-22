"""Session-wide test isolation from the git repository that invoked pytest.

A git hook (the pre-push certification) runs with repository-local variables such as
GIT_DIR in its environment. Tests that build throwaway repositories, and the CLI code they
exercise, would otherwise run every git command against the invoking repository instead of
their fixtures (#45). Git names its own repository-local variables, so that list is removed
before any test runs; git then discovers each repository from the working directory.
"""

import os
import subprocess


def _repository_local_git_variables():
    """!
    @brief Names git's repository-local environment variables (`git rev-parse --local-env-vars`).
    @return Set of variable names, with the hook-exported ones added in case git cannot be queried.
    """
    try:
        listed = subprocess.run(["git", "rev-parse", "--local-env-vars"], check=True,
                                capture_output=True, text=True).stdout.split()
    except (OSError, subprocess.CalledProcessError):
        listed = []
    # Fallback if git is absent or the query fails: the variables a hook exports.
    return set(listed) | {"GIT_DIR", "GIT_WORK_TREE", "GIT_INDEX_FILE", "GIT_PREFIX",
                          "GIT_OBJECT_DIRECTORY", "GIT_ALTERNATE_OBJECT_DIRECTORIES",
                          "GIT_COMMON_DIR"}


for _name in _repository_local_git_variables():
    os.environ.pop(_name, None)

"""Fail a PR that changes a project's source without raising its pyproject.toml version.

A project is any directory holding a pyproject.toml; the repo root counts only when no
other directory holds one (a workspace root is not a project). Its source is src/** when it
has a src/ directory, else its package directory (the project name with - as _), else every
*.py file outside tests/; a change to [project] dependencies or optional-dependencies counts
too. Versions compare as PEP 440.
"""

import argparse
import subprocess
import sys
from collections.abc import Iterable
from pathlib import Path, PurePosixPath

import tomllib
from packaging.version import InvalidVersion, Version

DEPENDENCY_KEYS = ("dependencies", "optional-dependencies")
SHOWN_PATHS = 3


def git(*args: str) -> str:
    # trusted: fixed git subcommands run by CI
    return subprocess.run(  # noqa: S603
        ["git", *args],  # noqa: S607
        check=True,
        capture_output=True,
        text=True,
    ).stdout


def read_toml(ref: str | None, path: str) -> dict | None:
    """The parsed file at ref, or in the working tree when ref is None; None if absent."""
    try:
        text = git("show", f"{ref}:{path}") if ref else Path(path).read_text("utf-8")
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None
    return tomllib.loads(text)


def owning_project(path: str, projects: Iterable[str]) -> str | None:
    """The deepest project directory containing path."""
    parents = {str(parent) for parent in PurePosixPath(path).parents}
    owners = [project for project in projects if project in parents]
    return max(owners, key=len, default=None)


def is_source(relative: str, source_dir: str | None) -> bool:
    parts = PurePosixPath(relative).parts
    if source_dir:
        return parts[0] == source_dir
    return relative.endswith(".py") and "tests" not in parts


def join(project: str, path: str) -> str:
    return path if project == "." else f"{project}/{path}"


def source_dir(project: str, pyproject: dict) -> str | None:
    """src, else the package directory, when git tracks it; None for neither."""
    package = pyproject.get("project", {}).get("name", "").replace("-", "_")
    for candidate in ("src", package):
        if candidate and git("ls-files", join(project, candidate)):
            return candidate
    return None


def dependencies(pyproject: dict | None) -> dict:
    project = (pyproject or {}).get("project", {})
    return {key: project.get(key) for key in DEPENDENCY_KEYS}


def check(base: str) -> list[tuple[str, str]]:
    """(pyproject path, message) for every project that needs a bump and lacks one."""
    projects = {
        str(PurePosixPath(path).parent)
        for path in git("ls-files", "*pyproject.toml").splitlines()
        if path.endswith("pyproject.toml")
    }
    if len(projects) > 1:
        projects.discard(".")
    changed = git("diff", "--name-only", "--diff-filter=ACMRD", f"{base}...HEAD").splitlines()
    touched: dict[str, list[str]] = {}
    for path in changed:
        project = owning_project(path, projects)
        if project:
            relative = path if project == "." else path[len(project) + 1 :]
            touched.setdefault(project, []).append(relative)

    failures = []
    for project in sorted(touched):
        pyproject_path = join(project, "pyproject.toml")
        head, old = read_toml(None, pyproject_path), read_toml(base, pyproject_path)
        if head is None or old is None:
            continue  # project removed, or new in this PR
        sources = source_dir(project, head)
        reasons = [rel for rel in touched[project] if is_source(rel, sources)]
        if dependencies(head) != dependencies(old):
            reasons.append("pyproject.toml dependencies")
        if not reasons:
            continue
        new_raw = head.get("project", {}).get("version", "")
        old_raw = old.get("project", {}).get("version", "")
        try:
            bumped = Version(new_raw) > Version(old_raw)
        except InvalidVersion:
            failures.append(
                (pyproject_path, f"invalid PEP 440 version ({old_raw!r} -> {new_raw!r})")
            )
            continue
        if not bumped:
            name = head.get("project", {}).get("name", project)
            sample = ", ".join(reasons[:SHOWN_PATHS]) + (
                " ..." if len(reasons) > SHOWN_PATHS else ""
            )
            failures.append(
                (
                    pyproject_path,
                    f"{name} changed ({sample}) but version {new_raw} is not above {old_raw}",
                )
            )
    return failures


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base", required=True, help="base commit of the PR")
    args = parser.parse_args()
    failures = check(args.base)
    for path, message in failures:
        print(f"::error file={path}::{message}")
    if not failures:
        print("every changed project has a raised version")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())

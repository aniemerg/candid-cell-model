"""Merge a local author tip in isolation. Advance the runnable branch only on success.

Run from the author worktree with the destination worktree as the argument.
The shared application and changed tests run on the merged tree, even when
several authors started from the same commit. Only integration is serialized.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
import os
from pathlib import Path
import subprocess
import tempfile
from time import monotonic


def git(root: Path, *args: str) -> str:
    return subprocess.check_output(["git", *args], cwd=root, text=True).strip()


def check(tree: Path, python: Path, previous: str) -> None:
    env = dict(os.environ, PYTHONPATH=str(tree / "src"))
    changed = git(tree, "diff", "--name-only", "--diff-filter=ACMR", previous, "HEAD")
    tests = {p for p in changed.splitlines() if p.startswith("tests/test_") and p.endswith(".py")}
    interval = "tests/test_shared_intervals.py"
    tests.discard(interval)

    def run_tests(paths: list[str]) -> None:
        # Each process imports the same immutable candidate, with no shared
        # pytest cache. Both must finish before the worktree is removed.
        subprocess.run([str(python), "-B", "-m", "pytest", "-q", "-p", "no:cacheprovider", *paths],
                       cwd=tree, env=env, check=True)

    if not tests:
        run_tests([interval])
        return
    # The three-run whole-cell comparison and the author's focused tests
    # are independent. Keep the merge itself serialized.
    with ThreadPoolExecutor(max_workers=2) as workers:
        combined = workers.submit(run_tests, [interval])
        focused = workers.submit(run_tests, sorted(tests))
        combined.result()
        focused.result()


def integrate(source: Path, target: Path) -> None:
    if source == target or git(source, "rev-parse", "--path-format=absolute", "--git-common-dir") != git(
        target, "rev-parse", "--path-format=absolute", "--git-common-dir"
    ):
        raise ValueError("Use separate worktrees of the same repository.")
    tip = git(source, "rev-parse", "HEAD")
    python = target / ".venv/bin/python"
    queued = monotonic()
    with (target / ".venv/integration.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        started = monotonic()
        base = git(target, "rev-parse", "HEAD")
        if git(target, "merge-base", tip, base) == tip:
            print("Already integrated", tip)
            return
        if git(target, "status", "--porcelain", "--untracked-files=no"):
            raise RuntimeError("Shared tracked files are being edited. Retry after the edit.")
        merged = subprocess.run(["git", "merge-tree", "--write-tree", base, tip],
                                cwd=target, capture_output=True, text=True)
        if merged.returncode:
            raise RuntimeError(merged.stdout + merged.stderr + "\nResolve in the author worktree.")
        candidate = git(target, "commit-tree", merged.stdout.splitlines()[0], "-p", base, "-p", tip,
                        "-m", f"Integrate {git(source, 'show', '-s', '--format=%s', tip)}")
        with tempfile.TemporaryDirectory(prefix="shared-cell-") as temp:
            tree = Path(temp) / "candidate"
            git(target, "worktree", "add", "--quiet", "--detach", str(tree), candidate)
            try:
                check(tree, python, base)
            finally:
                git(target, "worktree", "remove", str(tree))
        if git(target, "rev-parse", "HEAD") != base:
            raise RuntimeError("Shared tip moved during the run. Retry against its new tip.")
        print(git(target, "merge", "--ff-only", candidate))
        print("Integrated", tip, "as", candidate,
              f"({started-queued:.1f}s waiting, {monotonic()-started:.1f}s integrating)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    integrate(Path(git(Path.cwd(), "rev-parse", "--show-toplevel")), args.target.resolve())

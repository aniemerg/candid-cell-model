"""From an author worktree, merge its tip into the shared worktree and run the cell."""

import fcntl
from pathlib import Path
import subprocess
import sys


def main() -> None:
    source = Path(__file__).resolve().parents[1]
    target = Path(sys.argv[1]).resolve()
    tip = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=source, text=True).strip()
    # Serialize authors sharing one destination. The lock is released on exit.
    with (target / ".venv" / "integration.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        python = str(target / ".venv" / "bin" / "python")
        subprocess.run(["git", "merge", "--no-ff", "--no-edit", tip], cwd=target, check=True)
        subprocess.run([python, "-B", "-m", "runs.shared_cell"], cwd=target, check=True)
        paths = sorted(p.name for p in (target / "tests").glob("test_*.py")
                       if p.stem.startswith(("test_shared_", "test_prc2_", "test_ezh1",
                                             "test_methylation", "test_acetylation", "test_accessibility")))
        subprocess.run([python, "-B", "-m", "pytest", "-q", *("tests/" + p for p in paths)],
                       cwd=target, check=True)


if __name__ == "__main__":
    main()

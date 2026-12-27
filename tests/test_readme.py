"""The Python on the README runs, and its numbers are the current ones."""

from __future__ import annotations

import contextlib
import io
import re

import runs
from examples.outputs import OUTPUTS
from runs import tables

README = (runs.HERE.parent / "README.md").read_text()


def test_every_python_block_on_the_readme_runs() -> None:
    blocks = re.findall(r"```python\n(.*?)```", README, flags=re.DOTALL)
    assert len(blocks) >= 6
    namespace: dict[str, object] = {}
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        for block in blocks:
            exec(compile(block, "README.md", "exec"), namespace)  # noqa: S102
    shown = re.findall(r"```text\n(.*?)```", README, flags=re.DOTALL)
    assert printed.getvalue() in shown, "the finding printed on the page is what the engine prints"


def test_the_counts_on_the_readme_are_current() -> None:
    rows = [row for table in tables.tables() for row in table.rows]
    assert f"**{len(rows)} values, all in agreement**" in README
    assert f"{len(rows)} of {len(rows)} values agree" in README
    assert f"The {len(OUTPUTS)} blocks of text the edition prints" in README
    from tests.test_edition_surface import NEEDED_NO_ENGINE, REUSED

    assert f"{len(REUSED)} of {len(REUSED) + len(NEEDED_NO_ENGINE)} run here unchanged" in README


def test_every_link_on_the_pages_of_this_folder_resolves() -> None:
    here = runs.HERE.parent
    for page in ("README.md", "CALLS.md", "RESULTS.md"):
        text = (here / page).read_text()
        for target in re.findall(r"\]\(([^)#]+)(?:#[^)]*)?\)", text):
            if target.startswith("http"):
                continue
            assert (here / target).exists(), f"{page} links to {target}, which does not exist"

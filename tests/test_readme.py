"""The Python on the engine page runs, and its numbers are the current ones."""

from __future__ import annotations

import contextlib
import io
import re

import runs
from examples.outputs import OUTPUTS
from runs import tables

ENGINE = (runs.HERE.parent / "docs/engine.md").read_text()


def test_every_python_block_on_the_engine_page_runs() -> None:
    blocks = re.findall(r"```python\n(.*?)```", ENGINE, flags=re.DOTALL)
    assert len(blocks) >= 6
    namespace: dict[str, object] = {}
    printed = io.StringIO()
    with contextlib.redirect_stdout(printed):
        for block in blocks:
            exec(compile(block, "engine.md", "exec"), namespace)  # noqa: S102
    shown = re.findall(r"```text\n(.*?)```", ENGINE, flags=re.DOTALL)
    assert printed.getvalue() in shown, "the finding printed on the page is what the engine prints"


def test_the_counts_on_the_engine_page_are_current() -> None:
    rows = [row for table in tables.tables() for row in table.rows]
    assert f"**{len(rows)} values, all in agreement**" in ENGINE
    assert f"{len(rows)} of {len(rows)} values agree" in ENGINE
    assert f"The {len(OUTPUTS)} blocks of text the edition prints" in ENGINE
    from tests.test_edition_surface import NEEDED_NO_ENGINE, REUSED

    assert f"{len(REUSED)} of {len(REUSED) + len(NEEDED_NO_ENGINE)} run here unchanged" in ENGINE


def test_every_link_on_the_pages_resolves() -> None:
    here = runs.HERE.parent
    for page in ("README.md", "CALLS.md", "RESULTS.md", "AGENTS.md", "docs/engine.md", "docs/cell.md", "docs/sources.md"):
        text = (here / page).read_text()
        folder = (here / page).parent
        for target in re.findall(r"\]\(([^)#]+)(?:#[^)]*)?\)", text):
            if target.startswith("http"):
                continue
            into_the_edition = (folder / target).resolve().is_relative_to(runs.EDITION)
            if into_the_edition and not runs.edition_is_here():
                continue  # the edition's pages are optional here
            assert (folder / target).exists(), f"{page} links to {target}, which does not exist"


def test_only_one_python_file_names_where_the_edition_is() -> None:
    """The edition may move to a repository of its own. One line here would then change."""
    here = runs.HERE.parent
    naming = [
        str(path.relative_to(here))
        for folder in ("src", "runs", "tests")
        for path in sorted((here / folder).rglob("*.py"))
        if "interface-" + "synthesis" in path.read_text()
    ]
    assert naming == ["runs/__init__.py"]

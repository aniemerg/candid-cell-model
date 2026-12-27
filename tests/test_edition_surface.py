"""The third edition's own files run unchanged on this package.

The examples are imported from ``python-framework/examples``, the files the
edition's pages are built from, kept here unchanged. Every block of text the
edition prints must come out of this package the same, character for
character. The Stage 2 tests of each chapter are loaded from where they are
and run here too.
"""

from __future__ import annotations

import importlib.util
from collections.abc import Callable
from pathlib import Path
from types import ModuleType

import pytest

from examples.outputs import HERE as EXAMPLES
from examples.outputs import OUTPUTS

STAGE_2 = EXAMPLES.parent / "tests"

NEEDED_NO_ENGINE = {"test_no_run_in_these_chapters_can_be_executed"}
"""Stage 2 tests that assert execution is unavailable. Here it is available."""


@pytest.mark.parametrize("name", sorted(OUTPUTS))
def test_every_printed_block_of_the_edition_is_reproduced(name: str) -> None:
    assert OUTPUTS[name]() == (EXAMPLES / name).read_text()


def _stage_2(name: str) -> ModuleType:
    spec = importlib.util.spec_from_file_location(f"stage_2_{name}", STAGE_2 / f"{name}.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _tests(name: str) -> list[tuple[str, Callable[[], None]]]:
    module = _stage_2(name)
    return [
        (f"{name}::{key}", value)
        for key, value in sorted(vars(module).items())
        if key.startswith("test_") and callable(value) and key not in NEEDED_NO_ENGINE
    ]


REUSED = [
    case
    for name in ("test_core", "test_chapters_records", "test_chapters_structure", "test_chapters_laws")
    for case in _tests(name)
]


@pytest.mark.parametrize("case", [c for _, c in REUSED], ids=[n for n, _ in REUSED])
def test_the_stage_2_tests_pass_unchanged(case: Callable[[], None]) -> None:
    case()


def test_the_reused_tests_were_found() -> None:
    assert len(REUSED) >= 60

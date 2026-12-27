"""Chapters 3, 5, 12 and 16. Each table is computed by applying stipulated changes to a record."""

import pytest

from cellmodel import Connections, Inapplicable, Known, amol, s
from examples.ch03_references import chain
from examples.ch05_assemblies import caps, inventory
from examples.ch12_structure import join
from examples.ch16_inheritance import division, job

# ----- chapter 3 · references --------------------------------------------------


def test_three_references_follow_three_things() -> None:
    table = []
    for now in (chain.R, chain.after_a, chain.after_b):
        slot = chain.third_now(now)
        table.append(
            (
                chain.bearer if chain.bearer in now.attached else None,
                slot if isinstance(slot, str) else "No such slot",
                chain.first_report,
                now.rank(chain.bearer),
            )
        )
    assert table == [("c", "c", "c", 3), ("c", "d", "c", 2), ("c", "No such slot", "c", 1)]


def test_detaching_keeps_the_earlier_chain_and_the_detached_identity() -> None:
    assert chain.R.attached == ("a", "b", "c", "d")
    assert chain.after_b.attached == ("c", "d") and chain.after_b.detached == ("a", "b")
    assert isinstance(chain.after_b.rank("a"), Inapplicable)


# ----- chapter 5 · assemblies --------------------------------------------------


def test_one_inventory_answers_three_different_counts() -> None:
    run = caps.one_free_one_incorporated
    assert inventory.total(run, "P47756") == Known(3)
    assert inventory.loose(run, "P47756") == Known(1)
    assert inventory.intact_available(run) == Known(1)
    assert inventory.total(run, "P52907") == Known(2)
    assert inventory.loose(run, "P52907") == Known(0)


def test_a_second_view_of_a_copy_creates_no_copy() -> None:
    seen_twice = inventory.Inventory(caps=(caps.c1,), loose=(caps.p1,))
    assert inventory.total(seen_twice, "P47756") == Known(1)


# ----- chapter 12 · structure --------------------------------------------------


def test_one_local_join_has_different_consequences_in_two_structures() -> None:
    def row(before: Connections) -> tuple[int, tuple[int, int], tuple[int, int]]:
        after = join.join(before)
        return (
            len(after.links) - len(before.links),
            (before.separate_parts(), after.separate_parts()),
            (before.independent_loops(), after.independent_loops()),
        )

    assert row(join.history_I) == (1, (2, 1), (0, 0))
    assert row(join.history_II) == (1, (1, 1), (0, 1))


def test_direct_passage_and_reachability_are_different_questions() -> None:
    for before in (join.history_I, join.history_II):
        assert not before.direct("p", "q") and join.join(before).direct("p", "q")
    assert not join.history_I.reachable("p", "q")
    assert join.history_II.reachable("p", "q")


# ----- chapter 16 · inheritance ------------------------------------------------


def test_the_claim_takes_one_whole_piece() -> None:
    parent = division.at_1s.cells["P"]
    assert (parent.free, parent.held, parent.finished) == (5, 1, 0)
    (pending,) = division.at_1s.jobs
    assert (pending.subject, pending.due) == ("k7", 5 * s)


def test_the_split_accounts_for_everything_once() -> None:
    left, right = division.at_2s.cells["L"], division.at_2s.cells["R"]
    assert left.tracer + right.tracer == 12 * amol
    assert left.concentration == right.concentration == 3 * amol / division.fL
    assert left.pieces + right.pieces == 6
    assert (left.free, left.held, right.free, right.held) == (1, 1, 4, 0)
    assert division.at_2s.owner_of("k7") == "L"
    assert isinstance(division.at_2s.holdings("P"), Inapplicable)


def test_the_job_finishes_once_in_the_daughter_that_holds_the_carrier() -> None:
    left, right = division.at_5s.cells["L"], division.at_5s.cells["R"]
    assert (left.free, left.held, left.finished) == (1, 0, 1)
    assert (right.free, right.held, right.finished) == (4, 0, 0)
    assert division.at_5s.jobs == ()


def test_a_split_that_loses_material_or_strands_a_held_piece_is_refused() -> None:
    left, right = division.at_2s.cells["L"], division.at_2s.cells["R"]
    with pytest.raises(ValueError, match="tracer"):
        job.divide(
            division.at_1s, "P", into={"L": left, "R": job.Holdings(right.volume, 8 * amol, 4)}
        )
    with pytest.raises(ValueError, match="follows its carrier"):
        stranded = job.Holdings(left.volume, left.tracer, free=2, carriers=left.carriers)
        elsewhere = job.Holdings(right.volume, right.tracer, free=3, held=1)
        job.divide(division.at_1s, "P", into={"L": stranded, "R": elsewhere})
    with pytest.raises(ValueError, match="exactly one destination"):
        twice = job.Holdings(right.volume, right.tracer, free=4, carriers=left.carriers)
        job.divide(division.at_1s, "P", into={"L": left, "R": twice})

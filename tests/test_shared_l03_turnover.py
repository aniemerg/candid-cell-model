"""Compare two routes out of the same synthetic tetramer pulse."""

import pytest

from cellmodel import T, U
from runs import shared_cell as sc
from runs.contributions import destinations as d, l03_turnover as turnover
from tests.test_shared_cell import amount, settled


def test_only_dissociation_resupplies_assembly() -> None:
    pulse = sc.expanded.changing({d.tetramer: 1 * U}, label="One tetramer unit").with_parameters(
        {d.transport.uptake: 0 / T}, label="Isolate matrix pulse from new precursor",
    )
    recycled = settled(pulse)
    lost = settled(pulse.with_parameters(
        {turnover.dissociation.release: 0 / T, turnover.clearance.loss: 0.15 / T},
        label="Matched exit rate, all retired",
    ))
    mixed = settled(pulse.with_parameters(
        {turnover.clearance.loss: 0.15 / T}, label="Both routes",
    ))
    made = d.assembly.assemble.extent
    assert amount(recycled, made, 4) > amount(mixed, made, 4) > amount(lost, made, 4) == 0
    assert amount(recycled, d.tetramer, 4) > amount(lost, d.tetramer, 4)
    assert amount(recycled, turnover.cleared, 4) == 0
    for result in (recycled, lost, mixed):
        for t in (0, 1, 2, 4):
            released = amount(result, turnover.dissociation.separate.extent, t)
            retired = amount(result, turnover.cleared, t)
            free = amount(result, d.subunit, t)
            assert retired == pytest.approx(4 * amount(result, turnover.clearance.remove.extent, t))
            assert free == pytest.approx(4 * (released - amount(result, made, t)))
            assert free + retired + 4 * amount(result, d.tetramer, t) == pytest.approx(4)


def test_empty_matrix_can_receive_translated_subunits() -> None:
    from runs.expression_inventory import aldh2_mrna

    pulse = sc.expanded.changing({aldh2_mrna: 1 * U}, label="Message into empty matrix")
    result = pulse.execute(until=1 * T)
    assert result.status == "settled", result.status
    delivered = amount(result, d.transport.deliver.total, 1)
    assembled = amount(result, d.tetramer, 1)
    assert assembled > 0
    assert delivered == pytest.approx(amount(result, d.subunit, 1) + 4 * assembled)

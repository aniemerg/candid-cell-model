"""Does ADP activation divert matrix NAD from assembled ALDH2?"""

import pytest

from cellmodel import T, U
from runs.contributions import destinations as d, l03_oxidation as ox, l10_idh3 as i
from runs.shared_cell import expanded
from tests.test_shared_cell import amount, settled


def test_adp_activation_changes_nad_competition():
    pulse = expanded.changing(
        {i.isocitrate: 2 * U, d.tetramer: 1 * U}, label="Matrix substrate pulse",
    ).with_parameters({d.transport.uptake: 0 / T}, label="No further ALDH2 import")
    activated = settled(pulse)
    basal = settled(pulse.with_parameters(
        {i.idh3.sensitivity: 0 / U}, label="ADP-insensitive IDH3",
    ))
    assert amount(activated, ox.nadh, 2) > amount(basal, ox.nadh, 2) > 0
    assert amount(basal, ox.carboxylate, 4) > amount(activated, ox.carboxylate, 4) > 0
    for result in (activated, basal):
        for t in (0, 1, 2, 4):
            assert amount(result, i.active, t) == pytest.approx(1)
            converted = amount(result, i.idh3.convert.extent, t)
            assert amount(result, i.isocitrate, t) + converted == pytest.approx(2)
            assert amount(result, i.alpha_ketoglutarate, t) == pytest.approx(converted)
            assert amount(result, i.co2, t) == pytest.approx(converted)
            reduced = amount(result, ox.nadh, t)
            assert reduced + amount(result, ox.nad, t) == pytest.approx(1)

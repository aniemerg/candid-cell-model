import pytest

from cellmodel import T, U
from runs import accessibility as ac, shared_cell as sc
from runs.contributions import l01_arp as arp, l01_priming as p, l10_exchange as energy
from runs.expression_inventory import actb_protein
from tests.test_shared_cell import amount, settled


def test_priming_diverts_pump_supply_and_enables_branch_growth():
    plan = sc.expanded.changing(
        {p.latent: 1 * U, actb_protein: 1 * U}, label="Unprimed cohort",
    ).with_parameters({ac.pausing.loading: 0 / T}, label="No new loading")
    supplied = settled(plan)
    blocked = settled(plan.with_parameters(
        {p.priming.conversion: 0 / (U * T)}, label="No priming",
    ))
    pump = energy.pump.hydrolyze.total
    growth = arp.branching.addition.total
    assert amount(supplied, growth, 4) > amount(blocked, growth, 4) == 0
    assert amount(blocked, pump, 4) > amount(supplied, pump, 4) > 0
    for result in (supplied, blocked):
        for t in (0, 1, 2, 4):
            primed = amount(result, p.priming.prime.extent, t)
            assert amount(result, p.latent, t) + primed == pytest.approx(1)
            assert amount(result, arp.free, t) + amount(result, arp.bound, t) == pytest.approx(primed)
            assert amount(result, energy.atp_c, t) + amount(result, energy.adp_c, t) == pytest.approx(3)
            assert amount(result, energy.atp_c, t) + primed + amount(result, pump, t) <= (
                1 + amount(result, energy.exchange.swap.extent, t) + 1e-8
            )

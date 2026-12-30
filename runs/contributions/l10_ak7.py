"""Q96M32 RHEA:12973. Optional motile cilium AK7 cohort.

PMID 20537283 connects apical AK7 with beating in human nasal cells.
Use the same intact axoneme fraction as l12_saxo1 for effective site
access and rapid exchange with cytosolic adenylates as for spoke work.
A high ADP pulse can regenerate ATP, while increasing AMP favors
return to ADP. Either direction preserves adenine and phosphate totals.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_saxo1 import exposed, protected
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CiliaryAdenylates(Component):
    source = (
        "PMID 21080915 recombinant AK7 AMP Km 1 µM, distinct from "
        "dAMP 28 µM. Use 1 mM/U, 1 U ATP half scale, unit equilibrium "
        "ratio and 0.3/T maximum as in l12_ak8. Assume permissive Mg "
        "and uniform site density per intact unit of track."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    coated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    _available = enzyme * (bare + coated) / (1 * U)
    _scale = turnover * _available / ((0.001 * U + amp) * (1 * U + atp) + adp * adp)
    recover = cycle(
        rate=_scale * adp * adp,
        per_cycle=[spend(2, adp), form(1, atp), form(1, amp)], publish_extent=True,
    )
    return_adp = cycle(
        rate=_scale * atp * amp,
        per_cycle=[spend(1, atp), spend(1, amp), form(2, adp)], publish_extent=True,
    )


active = cell.stock(cilium, "active_ak7", U)
route = CiliaryAdenylates(
    enzyme=active, bare=exposed, coated=protected, atp=atp_c, adp=adp_c, amp=amp,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional ciliary delivery pulse."),
    degradation(active, 0.05 / T, source="Borrow AK8 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

parts = (*parts, *shared_draws(active))

"""AMPK inhibition of cytosol-facing ACC2 during its optional pulse.

PMID 19900410, phosphorylated human ACC2 biotin carboxylase domain.
Ser222 phosphorylation disrupts assembly. Assume the available alpha1
beta1 gamma2 AMPK cohort can reach the site. A single modification
removes one ACC2 site from the pool supplying local CPT1 inhibitor.
Measure bound CPT1 alongside carboxylation. Count phosphate retained
on disabled ACC2 and one ADP per transfer. No recovery over this pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_acacb import active as acc2
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_ampk import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AccInhibition(Component):
    source = (
        "Q13131 RHEA:17989. Reuse the EnergyBrake AMP response and "
        "0.4/T unit kinase and ATP basal hazard. Assume independent "
        "access to this substrate, buffered protons and stable marked sites."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    disabled: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.4 / (U * U * T), nonnegative=True)
    _gain = 1 + 9 * signal / (signal + 0.5 * U + atp)
    inhibit = cycle(
        rate=activity * kinase * available * atp * _gain,
        per_cycle=[move(1, available, disabled), move(1, atp, adp)],
        publish_extent=True,
    )


disabled = cell.stock(cytosol, "outer_surface_acc2_ps222", U)
parts: tuple[Component, ...] = (
    AccInhibition(kinase=active, signal=amp, available=acc2, disabled=disabled, atp=atp_c, adp=adp_c),
    Access(pool=acc2).named("outer_surface_acc2_access"),
)
start: dict[Stock, Quantity] = {disabled: 0 * U}

"""Recruit the common FAK/Src cohort to a CASS4-positive adhesion.

Q9NQ75, PMID 18256281 reports HEPL/FAK association and regulation
of adhesion-associated FAK activity. Assume local paxillin access
when CASS4 captures a competent FAK/Src unit. This provides an
alternative to MET recruitment and does not establish direct
CASS4 catalysis or an obligatory route.

At fixed FAK/Src vary CASS4 and compare paxillin phosphorylation
and MET-responsive PEAK1 marking. The occupied state retains one
CASS4 and one FAK/Src, protected from free turnover. Count one ATP
per phosphate carried by the common single and double intermediates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_met_pxn import enzyme, reaction, pxn, single, double, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdhesionCapture(Component):
    source = (
        "Assume 1 T capture at unit input and 2 T residence at a "
        "prelocalized site. Apply the MET relay per-site transfer "
        "scale to accessible Y31 and Y118 under dilute substrate "
        "conditions. Spatial recruitment alone supplies the gain."
    )
    adapter: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    once: Stock = reads_amount(U)
    twice: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=bind * adapter * kinase,
                    per_cycle=[move(1, adapter, active), spend(1, kinase)])
    release = cycle(rate=off * active, per_cycle=[move(1, active, adapter), form(1, kinase)])
    _rate = reaction.activity * active * atp
    first = cycle(rate=2 * _rate * free, per_cycle=[move(1, free, once), move(1, atp, adp)])
    second = cycle(rate=_rate * once, per_cycle=[move(1, once, twice), move(1, atp, adp)],
                   publish_extent=True)


adapter = cell.stock(cytosol, "adhesion_cass4", U)
active = cell.stock(cytosol, "cass4_fak_src", U)
parts: tuple[Component, ...] = (
    AdhesionCapture(adapter=adapter, kinase=enzyme, active=active, free=pxn, once=single,
                    twice=double, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {adapter: 0 * U, active: 0 * U}

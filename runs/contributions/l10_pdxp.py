"""MAR04064. Human PDXP Q96GD0 acts on free PLP from PNPO and
PNP and PMP from vitamer salvage (MAR08724). PDXK can recover each
vitamer at one ATP each. Conserve B6 and release one phosphate per
hydrolysis with buffered water. Assume permissive Mg and negligible
protein substrates. A PMP pulse competes with PNPO for PLP production
and with PLP for PDXP, returning substrate to ATP-dependent PM salvage.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l02_pnpo import plp, pmp
from runs.contributions.l10_pm_salvage import pm
from runs.contributions.l09_phospho2 import pyridoxal
from runs.contributions.l09_slc49a4 import pnp, vitamin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class VitamerRelease(Component):
    source = (
        "PMID 14522954 and UniProt Q96GD0. Recombinant human PLP "
        "Km 2.5 micromolar, turnover PLP 1.52, PNP 1.25, PMP 0.45 per second "
        "at pH 7.4 and 37 C. Borrow ratio at assumed 1/T PLP maximum, "
        "10 micromolar/U and equal binding scales."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde_p: Stock = reads_amount(U)
    alcohol_p: Stock = reads_amount(U)
    amine_p: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _scale = turnover * enzyme / (0.25 * U + aldehyde_p + alcohol_p + amine_p)
    hydrolyze_pmp = cycle(rate=_scale * (0.45 / 1.52) * amine_p,
                          per_cycle=[move(1, amine_p, amine), form(1, pi)], publish_extent=True)
    hydrolyze_plp = cycle(rate=_scale * aldehyde_p,
                          per_cycle=[move(1, aldehyde_p, aldehyde), form(1, pi)], publish_extent=True)
    hydrolyze_pnp = cycle(rate=_scale * (1.25 / 1.52) * alcohol_p,
                          per_cycle=[move(1, alcohol_p, alcohol), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_pdxp", U)
reaction = VitamerRelease(enzyme=active, aldehyde_p=plp, alcohol_p=pnp,
                          amine_p=pmp, amine=pm,
                          aldehyde=pyridoxal, alcohol=vitamin, pi=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    Access(pool=pmp).named("pyridoxamine_phosphate_access"),
    Access(pool=pnp).named('pyridoxine_phosphate_access'),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }

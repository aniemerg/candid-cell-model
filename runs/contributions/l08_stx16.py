"""A finite gate on the existing endosomal GLUT4 return route.

O14662 row 22847 supports trans-Golgi localization. PMID 16828707,
3T3-L1 adipocytes, supports sorting from a fast cycling pathway to the
insulin-responsive store. PMID 23741049 implicates VPS45 in that step.
Borrow the dependence for a human illustrative pulse. Compare endosomal
GLUT4 and return_load.total with the same TRARG1 and initial transporter.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l08_trarg1 import internal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Stx16Gate(Component):
    source = (
        "O14662 GO:0031201. One effective partner set includes complementary "
        "SNAREs with permissive VPS45. Assume reversible assembly and rapid "
        "local reuse. Borrow 2/(U T) pairing scale from l11_exocyst to cap "
        "TRARG1 reloading at 1/T with 0.5 U competent sites. Cargo stays "
        "endosomal while waiting. No duplicate return or separate ATP cost."
    )
    syntaxin: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    # Assume half the initial 1 U pools remain unassembled at equilibrium.
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    assemble = cycle(
        rate=association * syntaxin * partners,
        per_cycle=[spend(1, syntaxin), spend(1, partners), form(1, sites)],
    )
    separate = cycle(
        rate=release * sites,
        per_cycle=[spend(1, sites), form(1, syntaxin), form(1, partners)],
    )
    access = share(waiting, capacity=pairing * sites * waiting, grant=proportional)


syntaxin = cell.stock(cytosol, "golgi_stx16", U)
partners = cell.stock(cytosol, "glut4_return_snare_partners", U)
sites = cell.stock(cytosol, "stx16_glut4_return_sets", U)
gate = Stx16Gate(syntaxin=syntaxin, partners=partners, sites=sites, waiting=internal)
parts: tuple[Component, ...] = (gate,)
# Defined stable protein cohorts, pre-equilibrated before the cargo pulse.
start: dict[Stock, Quantity] = {syntaxin: 0.5 * U, partners: 0.5 * U, sites: 0.5 * U}

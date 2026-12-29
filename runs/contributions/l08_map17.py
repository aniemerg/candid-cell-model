"""Q13113 PDZK1IP1 (MAP17) turns bare apical SGLT2 into the active carrier.

l08_sglt2 supplies preassembled SGLT2-MAP17. Resolve the assembly.
PMID 27288013 (Coady 2017): MAP17 raised SGLT2 activity in RNA-injected
Xenopus oocytes by two orders of magnitude and in opossum kidney cells,
without changing SGLT2 protein at the surface. A PDZK1IP1 splice variant
was found in familial renal glucosuria. PMID 34880493 and 38057552
resolve one MAP17 on TM13 of one human SGLT2.

Free MAP17 and bare SGLT2 enter as separate cohorts. One of each
forms one existing active complex. MAP17 leaves the inventory only
with that complex, through the loss l08_sglt2 already owns. Glucose
and Na follow the activated carrier, so HK1 trapping and the Na/K
pump respond. Bare SGLT2 keeps 1% of the complex turnover.

PMID 37217492 solved human SGLT1 with MAP17 as well. That is a
physical association. No SGLT1 activity change is supported, so
no MAP17 is reserved on SGLT1 and l10_sglt1 is left alone. That
omission is not evidence of zero occupancy.

Compare net sugar entry at equal bare SGLT2 with and without
MAP17. Total SGLT2 is bare plus complex. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_sglt2 import active
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Map17Assembly(Component):
    source = (
        "PMID 34880493 one MAP17 per SGLT2. Assume 1/(U T) encounter in "
        "the apical membrane at unit partners and no separation before "
        "the complex is retired whole. No off-rate has been measured. "
        "Folding, ER exit and delivery are absorbed in the cohort inputs."
    )
    partner: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * partner * bare,
                     per_cycle=[spend(1, partner), spend(1, bare), form(1, paired)],
                     publish_extent=True)


class BareSglt2(Component):
    source = (
        "PMID 27288013, two orders of magnitude lower activity without "
        "MAP17 in oocytes. Use 1% of the l08_sglt2 synthetic 0.45/T "
        "maximum and its borrowed 5 U glucose and 25 U Na midpoints "
        "(PMID 20980548), one Na per glucose, zero voltage, symmetric "
        "sides. Whether MAP17 changes the midpoints is not resolved."
    )
    carrier: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    turnover = parameter(0.0045 / T, nonnegative=True)
    glucose_half = parameter(5 * U, within=(0.001, 1000))
    sodium_half = parameter(25 * U, within=(0.001, 1000))
    _capacity = turnover * carrier / (glucose_half + cyt + bath) / (sodium_half + ni + no)
    enter = cycle(rate=_capacity * no * bath,
                  per_cycle=[move(1, no, ni), move(1, bath, cyt)], publish_extent=True)
    leave = cycle(rate=_capacity * ni * cyt,
                  per_cycle=[move(1, ni, no), move(1, cyt, bath)], publish_extent=True)


map17 = cell.stock(cytosol, "apical_free_pdzk1ip1", U)
bare = cell.stock(cytosol, "apical_sglt2_without_map17", U)
parts: tuple[Component, ...] = (
    Map17Assembly(partner=map17, bare=bare, paired=active).named("l08_map17_sglt2_assembly"),
    BareSglt2(carrier=bare, no=sodium_out, ni=sodium_in, cyt=glucose,
              bath=outside).named("l08_bare_sglt2_transport"),
    Access(pool=map17).named("l08_map17_access"),
    Access(pool=bare).named("l08_bare_sglt2_access"),
    # Neither protein has a modeled translation. Both are proximal
    # tubule cohorts, so each is an explicit input with zero default.
    synthesis(map17, 0 * U / T, source="Optional MAP17 cohort. Zero is a default, not a measurement."),
    degradation(map17, 0.1 / T, source="Assume the 10 T surface residence used for SGLT2."),
    synthesis(bare, 0 * U / T, source="Optional SGLT2 delivered without MAP17."),
    degradation(bare, 0.1 / T, source="PMID 27288013 equal surface SGLT2. Borrow the complex's 10 T."),
)
start: dict[Stock, Quantity] = {map17: 0 * U, bare: 0 * U}

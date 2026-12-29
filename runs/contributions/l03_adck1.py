"""Q86TW2 PMID 31125351 Fig 8B-C. Mammalian coexpression
increased long OPA1 cleavage. Test a kinase-independent increase
in capture by IMS-facing YME1L1. Assume a cohort with the S2 site
available. Do not infer direct ADCK1 binding or phosphorylation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_yme1l1 import active, atp_c, adp_c, phosphate_c
from runs.contributions.l11_rcc1l import resting, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix, cytosol
from runs.nuclear_inventory import cell


class S2Processing(Component):
    source = (
        "Isolate the ADCK1-dependent increment with assumed 1 U "
        "midpoint. Use the IMS orphan capture and release scales "
        "and one ATP minimum per processing event. Retain ligand "
        "on the short form. No return to the long OPA1 exchange cycle."
    )
    regulator: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    k = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=k * protease * long * regulator / (1 * U + regulator),
                    per_cycle=[move(1, long, held), spend(1, protease)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, long), form(1, protease)])
    process = cycle(rate=release * held * atp / (1 * U + atp),
                    per_cycle=[move(1, held, short), form(1, anchor), form(1, protease),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


# Count inner membrane ADCK1 under matrix. Preserve the cytosol
# index for IMS-facing OPA1 as in l11_rcc1l and l03_oma1.
factor = cell.stock(matrix, "inner_membrane_adck1", U)
anchor = cell.stock(cytosol, "opa1_s2_membrane_remnant", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {factor: 0 * U, anchor: 0 * U}
for label, client in (("gdp", resting), ("gtp", loaded)):
    held = cell.stock(cytosol, "yme1l1_opa1_" + label, U)
    short = cell.stock(cytosol, "ims_s2_opa1_" + label, U)
    parts += (
        S2Processing(regulator=factor, protease=active, long=client, held=held,
                     short=short, anchor=anchor, atp=atp_c, adp=adp_c,
                     pi=phosphate_c).named("adck1_" + label),
        Access(pool=held).named("yme_opa1_access_" + label),
    )
    start.update({held: 0 * U, short: 0 * U})
# Hold this regulatory pulse fixed. Compare competition with COX4I1
# for protease. Both held forms withhold one hexamer and a long
# chain. S2 remnant counts completed cuts independently of S1.

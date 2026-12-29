"""R03 Q8IW45 GO:0047453 IMP 527452. Marbaix et al. JBC 2011,
doi:10.1074/jbc.C111.310847, mammalian repair enzymes. Restrict to
the S epimer and ATP-dependent repair. Do not credit the R epimer
without epimerization. Follow an added damaged cohort alongside LDH4.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydrateRepair(Component):
    source = (
        "One ATP per recovered NADH, proton buffered. Assume unsaturated "
        "repair on a 1 T scale at unit enzyme and ATP, comparable to "
        "cytosolic ATP redistribution. No new reducing equivalent supplied "
        "except the one already in the damaged nucleotide."
    )
    enzyme: Stock = reads_amount(U)
    damaged: Stock = reads_amount(U)
    repaired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    restore = cycle(
        rate=activity * enzyme * damaged * atp,
        per_cycle=[move(1, damaged, repaired), move(1, atp, adp), form(1, phosphate)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_naxd", U)
damaged = cell.stock(cytosol, "s_nadhx", U)
repair = HydrateRepair(enzyme=enzyme, damaged=damaged, repaired=nadh, atp=atp_c,
                       adp=adp_c, phosphate=phosphate_c)
supply = synthesis(enzyme, 0.05 * U / T, source="Effective cytosolic supply balances loss at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Assumed 20 T lifetime, long compared with repair.")
parts: tuple[Component, ...] = (repair, supply, loss)
# Illustrative S-NADHX challenge one tenth of initial LDH4 NADH.
start: dict[Stock, Quantity] = {enzyme: 1 * U, damaged: 0.1 * U}

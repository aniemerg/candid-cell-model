"""Human-GEM MAR04654 and MAR04655, buffered proton. One oxidized folate enters
the same DHF stock that TYMS supplies. Compare recovery through DHFR
and diversion into FPGS tails at fixed NADH supply. Each net entry
oxidizes one NADH or NADPH. With the latter, passage from folic acid
through DHF to THF costs two NADPH, competing with TXNRD1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_mthfr import dhf
from runs.contributions.l05_dhfr import active
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l06_ldh4 import nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FolateEntry(Component):
    source = (
        "PMID 6882460 reports NADH-supported folate reduction in vitro "
        "with salt dependence. Borrow human liver pH 7.4 relative activity "
        "1/1300 vs DHF (PMC2730961 Table 2, as in l03_matrix_dhfr) "
        "on l05_dhfr dilute scale. Assume equal cofactor efficacy, "
        "and a provisional 1000-fold reduction bias at equal stocks "
        "to represent weak return flux. No measured equilibrium used."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    entry = parameter(1 / (1300 * U * U * T), nonnegative=True)
    back_ratio = parameter(0.001, nonnegative=True)
    reduce = cycle(rate=entry * enzyme * acid * reduced,
                   per_cycle=[move(1, acid, di), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=entry * back_ratio * enzyme * di * oxidized,
                    per_cycle=[move(1, di, acid), move(1, oxidized, reduced)], publish_extent=True)


folate = cell.stock(cytosol, "folic_acid", U)
# PMC2730961 directly measures the NADPH case. Use the inherited
# dilute scaling for competition through substrate availability.
phosphorylated = FolateEntry(enzyme=active, acid=folate, di=dhf,
                             reduced=nadph, oxidized=nadp).named("nadph_folate_entry")
parts: tuple[Component, ...] = (
    FolateEntry(enzyme=active, acid=folate, di=dhf, reduced=nadh, oxidized=nad),
    phosphorylated,
)
start: dict[Stock, Quantity] = {folate: 0 * U}

"""Link phospholipase output to BPNT1 substrate competition.

Vary membrane INPP5A at matched PLC input. Compare IP4 formation by
ITPKB and PAP removal by BPNT1. Keep one inositol backbone and release
one cytosolic phosphate per hydrolysis. Buffer water and Mg.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_bpnt1 import ip2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IpThreeClearance(Component):
    source = (
        "Q14642 RHEA:19797, PMID 40969890 annotated apparent Km "
        "12 micromolar for soluble Ins(1,4,5)P3. Use local 10 micromolar/U. "
        "Assume well-mixed access to the cytosolic face, low IP4 occupancy "
        "and 1/T maximal turnover comparable to l12_itpkb. No conversion "
        "from seconds to T. Exclude membrane phosphoinositides."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * enzyme * substrate / (1.2 * U + substrate),
                    per_cycle=[move(1, substrate, product), form(1, phosphate)],
                    publish_extent=True)


active = cell.stock(cytosol, "membrane_active_inpp5a", U)
reaction = IpThreeClearance(enzyme=active, substrate=ip3, product=ip2, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume unit membrane cohort including lipid anchoring."),
    degradation(active, 0.05 / T, source="Borrow MTM1 mean active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

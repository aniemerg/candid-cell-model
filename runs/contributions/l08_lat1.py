"""Human-GEM MAR05070. Select SLC7A5-CD98 and resolve the
obligatory partner missing from simple histidine uniport. PMID
26256001 supports asymmetric histidine antiport in reconstituted
LAT1. doi:10.1038/s41598-020-73757-y Fig 2 with cholesterol gave
0.87 mM internal and 22.6 µM external histidine Km. Use 100 µM/U
as for LAT2. Keep membrane composition fixed.

During extracellular leucine loading compare HARS1 charging and
leucine-limited cargo completion at equal SNAT5 input. Count one
histidine released per leucine delivered, with no net Na transport
by LAT1. Ignore reverse leucine transfer during this initial pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_snat5 import bath, his
from runs.contributions.l11_lat2 import leucine, outside_leu
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LatOne(Component):
    source = (
        "Assume surface heterodimers, independent face saturation "
        "and 1/T maximal exchange. Use 1 U external leucine midpoint "
        "as a LAT2-like reference and neglect other substrates except "
        "extracellular histidine competing for the outer site."
    )
    active: Stock = reads_amount(U)
    hi: Stock = reads_amount(U)
    ho: Stock = reads_amount(U)
    li: Stock = reads_amount(U)
    lo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _inner = hi / (8.7 * U + hi)
    _outer = lo / (1 * U + lo + ho / 0.226)
    exchange = cycle(rate=turnover * active * _inner * _outer,
                     per_cycle=[move(1, hi, ho), move(1, lo, li)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc7a5_cd98", U)
route = LatOne(active=active, hi=his, ho=bath, li=leucine, lo=outside_leu)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional assembled LAT1-CD98 delivery."),
    degradation(active, 0.1 / T, source="Borrow y+LAT2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

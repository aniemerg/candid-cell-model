"""Resolve the product of R-HSA-429961 beyond cap hydrolysis.

Human NT5C3B (UniProt Q969T7, PMID 23223233) hydrolyzes m7GMP.
Purified human cNIII-like at 37 C had Km about 8 micromolar and
kcat 0.24/s for m7GMP. Use the saturating form only. U and T lack
a concentration or seconds mapping. Assume 1 U half-saturation and
1/T maximal turnover per enzyme like cytosolic DcpS. Other substrates,
magnesium and water buffered. Pool nuclear DcpS products with the
cytosolic stock as in l04_nuclear_dcps.

At fixed short-cap input compare 0.1 vs 1 U active NT5C3B. Follow
free m7GMP and phosphate accessible to shared metabolism. Sum free
m7GMP and m7-guanosine against combined DcpS production. Hydrolysis
extent also counts phosphate released. Stop before nucleoside disposal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_dcps import m7gmp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethylGmpHydrolysis(Component):
    source = "EC 3.1.3.91. One free phosphate per dephosphorylated methylguanosine."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    nucleoside: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate / (substrate + 1 * U),
        per_cycle=[move(1, substrate, nucleoside), form(1, phosphate)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_nt5c3b", U)
m7g = cell.stock(cytosol, "7_methylguanosine", U)
route = MethylGmpHydrolysis(enzyme=active, substrate=m7gmp, nucleoside=m7g, phosphate=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.1 * U / T, source="Effective supply for a synthetic 1 U reference."),
    degradation(active, 0.1 / T, source="Borrow DcpS mean free enzyme lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, m7g: 0 * U}

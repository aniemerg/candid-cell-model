"""Q8N5C1 RHEA:29671. PMID 41894331 supports smooth muscle
surface localization and calcium regulation. Isolate the annotated
calcium pathway in an optional already-conducting pore cohort.
The slower reported CREB/CACNA1C expression response cannot set
a direct channel permeability and is excluded from this short pulse.

At fixed CaV input compare MYLK phosphorylation of LC20 and SERCA
recovery with equal initial bath calcium. Include all calcium moved
from bath into cytosol and subsequently pumped into stores. No ATP
permeation inferred from the distinct CALHM1/3 channel.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SurfaceCalciumEntry(Component):
    source = (
        "Assume fixed inward drive. Count open oligomers, absorbing "
        "lipid and voltage dependence into supplied active fraction. "
        "Choose 0.1/T bath transfer at unit pores, matching the "
        "reference open CaV cohort flux without channel calibration."
    )
    pores: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    entry = flow(source=external, target=internal, rate=permeability * pores * external,
                 publish_total=True)


active = cell.stock(cytosol, "surface_conducting_calhm5", U)
route = SurfaceCalciumEntry(pores=active, external=bath, internal=calcium)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional preactivated smooth muscle cohort."),
    degradation(active, 1 / T, source="Assume 1 T functional residence as for CaV closing."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

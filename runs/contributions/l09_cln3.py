"""Q13286. Nature doi:10.1038/s41586-022-05221-y, brain
lysosomes and cultured cells support CLN3-dependent clearance
of glycerophosphodiesters. Model net appearance of intact GPC
during a luminal hydrolysis-product pulse. Direct transporter
identity, counterion requirements and reverse flux unresolved.
Track one choline and one glycerophosphate across both pools,
then GPCPD1 and ATP-dependent CHKA at fixed PNPLA6 input.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l12_pnpla6 import gpc
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GPCExit(Component):
    source = (
        "Saturable net clearance with permissive luminal conditions. "
        "Assume half-response at 1 U and 1/T maximum per active "
        "membrane equivalent to approach GPCPD1 demand at unit inputs."
    )
    cln3: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    export = cycle(rate=maximum * cln3 * lumen / (half + lumen),
                   per_cycle=[move(1, lumen, outside)], publish_extent=True)


active = cell.stock(lysosome, "active_cln3", U)
lumen = cell.stock(lysosome, "glycerophosphocholine", U)
parts: tuple[Component, ...] = (
    GPCExit(cln3=active, lumen=lumen, outside=gpc),
    synthesis(active, 0.05 * U / T, source="Assume unit steady membrane availability."),
    degradation(active, 0.05 / T, source="Borrow 20 T illustrative lifetime from GPCPD1."),
)
start: dict[Stock, Quantity] = {active: 1 * U, lumen: 0 * U}

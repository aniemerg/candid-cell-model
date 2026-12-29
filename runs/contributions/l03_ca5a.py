"""P35218 RHEA:10748 PMID 24530203. Select hepatic CA5A alongside
CA5B. doi:10.1113/JP283579 summarizes human VA CO2 hydration kcat
2.9e5/s and Km 10 mM. Use the turnover ratio to the VB reference
9.5e5/s assuming similar effective CO2 half responses and equal active
site calibration. Preserve the common buffered equilibrium ratio.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l05_ca5b import co2, bicarbonate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LiverHydration(Component):
    source = (
        "Scale both directions from 4/(U T) VB hydration and 1/20 "
        "reverse fraction. Assume 6/T shared CO2 access above combined "
        "unit demand. Water and protons buffered as in l05_ca5b."
    )
    enzyme: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    limit = parameter(6 / T, nonnegative=True)
    activity = parameter((4 * 2.9 / 9.5) / (U * T), nonnegative=True)
    access = share(gas, capacity=limit * gas, grant=proportional)
    hydrate = flow(source=gas, target=base, rate=activity * enzyme * gas, publish_total=True)
    dehydrate = flow(source=base, target=gas, rate=activity * enzyme * base / 20, publish_total=True)


active = cell.stock(matrix, "zn_loaded_ca5a", U)
parts: tuple[Component, ...] = (
    LiverHydration(enzyme=active, gas=co2, base=bicarbonate),
    synthesis(active, 0 * U / T, source="Optional hepatic CA5A pulse with CPS1."),
    degradation(active, 0.1 / T, source="Borrow CA5B 10 T lifetime."),
)
# At fixed IDH3 production vary VA. Compare CPS1 and PCC withdrawals.
# Neither hydration route changes total inorganic carbon.
start: dict[Stock, Quantity] = {active: 0 * U}

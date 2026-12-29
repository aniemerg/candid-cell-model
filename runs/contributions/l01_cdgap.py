"""An ARHGAP31-sensitive route from CDC42 to the existing branch pool.

Supply a CDC42 pulse, free Arp2/3 and accessible ACTB polymer. Compare
Arp2/3 recruitment and Par capture with and without active GAP. GDP,
GTP and junction-bound CDC42 continue to account for the input pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l01_arp as arp, l11_fgd5 as cdc
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Cdc42Reset(Component):
    source = (
        "R03 Q2M1Z3 Reactome 680329-30 and PMID 9786927 support CDC42 "
        "and Rac specificity. Resolve only the existing CDC42 cohort. "
        "Add GAP-stimulated hydrolysis to basal reset, with free nucleotides "
        "and phosphate buffered as in l11_fgd5. Bound CDC42 is inaccessible. "
        "At 1 U GAP assume one extra basal reset hazard before allocation."
    )
    gap: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = flow(source=on, target=off, rate=activity * gap * on, publish_total=True)


class Cdc42BranchRecruitment(Component):
    source = (
        "Rohatgi et al. DOI 10.1016/S0092-8674(00)80732-1: N-WASP links "
        "Cdc42 stimulation to Arp2/3 actin assembly. Assume rapid N-WASP "
        "exchange, permissive local lipids and unsaturated response to "
        "free CDC42-GTP. Use l01_wash capture strength at unit activator "
        "as a synthetic scale. No change to turnover or branch growth law."
    )
    signal: Stock = reads_amount(U)
    sides: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    recruit = flow(
        source=mobile, target=bound, rate=capture * signal * sides * mobile, publish_total=True,
    )


active = cell.stock(cytosol, "active_arhgap31", U)
reset = Cdc42Reset(gap=active, on=cdc.gtp, off=cdc.gdp)
route = Cdc42BranchRecruitment(signal=cdc.gtp, sides=filament, mobile=arp.free, bound=arp.bound)
supply = synthesis(active, 0.1 * U / T, source="Assume unit steady active GAP including local targeting.")
loss = degradation(active, 0.1 / T, source="Match the illustrative FGD5 lifetime of 10 T.")
parts: tuple[Component, ...] = (reset, route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}

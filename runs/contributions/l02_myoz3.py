"""Optional skeletal-muscle MYOZ3 synthesis draws on shared ribosomes.

Q8TDC0 rows 568249-50 (IPI, O15273 and Q08209, PMID 11842093),
568331-2 (Z disc, IEA). Count telethonin and calcineurin A docking
equivalents. Assume independent binding surfaces permitting simultaneous
occupancy, with recruitment of calcineurin after Z-disc docking. No
phosphatase activity or competition with cardiac actin is implied.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share,
    spend,
)
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ZDiscRecruitment(Component):
    source = (
        "PMID 11842093 calsarcin-3 interaction studies. Test ordered "
        "reversible recruitment with identical illustrative rates of "
        "1/(U T) and 0.5/T as in l02_polarity. Hold partners stable."
    )
    mobile: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    calcineurin: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    dock = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=dock * mobile * sites,
                 per_cycle=[spend(1, mobile), spend(1, sites), form(1, docked)])
    detach = cycle(rate=leave * docked,
                   per_cycle=[spend(1, docked), form(1, mobile), form(1, sites)])
    capture = cycle(rate=recruit * docked * calcineurin,
                    per_cycle=[spend(1, docked), spend(1, calcineurin), form(1, joint)])
    release = cycle(rate=off * joint,
                    per_cycle=[spend(1, joint), form(1, calcineurin), form(1, docked)])


message, engaged, mobile, sites, docked, calcineurin, joint = (
    cell.stock(cytosol, "myoz3_" + stage, U)
    for stage in ("mrna", "ribosomes", "free", "telethonin_sites", "docked", "free_ppp3ca", "joint")
)
supply = tr.Translation(message=message, free=tr.free, engaged=engaged,
                        product=mobile).named("translate_myoz3")
loss = degradation(mobile, 0.1 / T, source="Assume 10 T mean lifetime of undocked scaffold.")
assembly = ZDiscRecruitment(mobile=mobile, sites=sites, docked=docked,
                            calcineurin=calcineurin, joint=joint)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (supply, loss, assembly,
    SharedDraw(pool=mobile).named("cytosol_myoz3_free_shared_draw"))
# Synthetic equal partner capacities await an optional stable message pulse.
start: dict[Stock, Quantity] = {
    message: 0 * U, engaged: 0 * U, mobile: 0 * U, sites: 1 * U,
    docked: 0 * U, calcineurin: 1 * U, joint: 0 * U,
}

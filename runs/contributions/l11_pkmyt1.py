"""Cytosolic transit exposes the shared cyclin B-CDK1 cohort to Myt1.

Compare NUP98 priming under matched WEE2 supply. Count nuclear, mobile,
docked, T14 and Y15 states together with existing nuclear retirement.
The two inhibitory forms remain distinct in this single-hit pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_wee2 import competent
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MytRetention(Component):
    source = (
        "Q99640 RHEA:46608, PMID 10373560 human Myt1 docking and "
        "cyclin B1-CDK1 trafficking. Borrow shuttling for a compatible "
        "oocyte pulse. Select Thr14 at the cytosolic ER/Golgi face. "
        "Assume phosphorylated cohort stays cytosolic before CDC25 "
        "recovery. Match WEE2 1 T unit transfer and equal binding, "
        "release and return hazards. Omit proton balance."
    )
    nuclear: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    outward = parameter(0.5 / T, nonnegative=True)
    inward = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    catalysis = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(nuclear, capacity=limit * nuclear, grant=proportional)
    export = flow(source=nuclear, target=mobile, rate=outward * nuclear)
    reenter = flow(source=mobile, target=nuclear, rate=inward * mobile)
    dock = cycle(rate=binding * enzyme * mobile,
                 per_cycle=[move(1, mobile, bound), spend(1, enzyme)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, mobile), form(1, enzyme)])
    mark = cycle(rate=catalysis * bound * atp,
                 per_cycle=[move(1, bound, modified), move(1, atp, adp), form(1, enzyme)],
                 publish_extent=True)


enzyme, mobile, bound, modified = (
    cell.stock(cytosol, name, U) for name in
    ("er_golgi_active_pkmyt1", "mobile_oocyte_cyclin_b_cdk1",
     "pkmyt1_cyclin_b_cdk1", "oocyte_cyclin_b_cdk1_pt14")
)
route = MytRetention(nuclear=competent, mobile=mobile, enzyme=enzyme, bound=bound,
                     modified=modified, atp=atp_c, adp=adp_c)
supply = synthesis(enzyme, 0 * U / T, source="Optional membrane Myt1 pulse.")
loss = degradation(enzyme, 0.1 / T, source="Borrow WEE2 10 T lifetime for free enzyme.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=enzyme).named("cytosol_er_golgi_active_pkmyt1_shared_draw"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (enzyme, mobile, bound, modified)}

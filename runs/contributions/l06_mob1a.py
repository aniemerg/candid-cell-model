"""Q9H8S9. Interpret the existing MOB1 cohort as MOB1A.
Vary free LATS1 capture by TRIP6 at fixed activated MST2.
Compare PP6 substrate release against LATS1 activation and
YAP1 retention. Count one MST2 and one MOB1A per intermediate
and add one LATS1 in the ternary. Each committed ternary spends
two ATP for MOB1 Thr35 and the LATS1 hydrophobic motif before
the existing LATS1 activation-loop step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_trip6 import lats
from runs.contributions.l06_map4k3 import primed, atp_c, adp_c
from runs.contributions.l12_ankrd28 import plain, marked
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MobCoupling(Component):
    source = (
        "PMID 26108669 human MST2-MOB1-LATS1 coupling. Assume "
        "preactivated MST2 with phosphorylated docking motif. "
        "Resolve Thr35 alone for MOB1, leaving Thr12 untracked. "
        "Assume 1/(U T) docking and 2 T escape as for TRIP6. "
        "Lump two transfers with one ATP-limited encounter at "
        "half the unit single-transfer rate. Free pair can also "
        "release marked MOB1 before capturing LATS1."
    )
    kinase: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * kinase * adaptor, per_cycle=[move(1, kinase, pair), spend(1, adaptor)])
    leave = cycle(rate=escape * pair, per_cycle=[move(1, pair, kinase), form(1, adaptor)])
    recruit = cycle(rate=binding * pair * target, per_cycle=[move(1, pair, ternary), spend(1, target)])
    detach = cycle(rate=escape * ternary, per_cycle=[move(1, ternary, pair), form(1, target)])
    mark = cycle(rate=transfer * pair * atp,
                 per_cycle=[move(1, pair, kinase), form(1, released), move(1, atp, adp)], publish_extent=True)
    couple = cycle(rate=0.5 * transfer * ternary * atp,
                   per_cycle=[move(1, ternary, kinase), form(1, product), move(2, atp, adp)], publish_extent=True)


active, pair, ternary = states = tuple(cell.stock(cytosol, name, U) for name in (
    "active_mst2", "active_mst2_mob1a", "active_mst2_mob1a_lats1",
))
parts: tuple[Component, ...] = (
    MobCoupling(kinase=active, adaptor=plain, target=lats, pair=pair, ternary=ternary,
                released=marked, product=primed, atp=atp_c, adp=adp_c),
    Access(pool=active).named("active_mst2_access"),
    synthesis(active, 0 * U / T, source="Optional preactivated MST2 cohort."),
    degradation(active, 0.1 / T, source="Match free MAP4K3 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

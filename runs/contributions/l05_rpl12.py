"""RPL12 occupancy and stalk completion before NMD3 release.

P30050 PMID 23636399 supports one uL11. PMID 32669547 detects
uL11 on human NMD3 particles. PMC2925414 Fig 3 supports dependence
of mammalian MRTO4 recycling on DUSP12 and P0. Assume initial nuclear
uL11 capture, export with preloaded NMD3 and MRTO4, DUSP12 recruitment
and P0 exchange. No phosphatase reaction assigned to this transition.

Redistribute a subset of l08_lsg1.particle to the optional nuclear
cohort. Compare LSG1 recovery and ASK1 access to DUSP12 across RPL12
supplies. Count one NMD3 and large RNA set throughout. Count one uL11
from transit onward, release one MRTO4 and retain one P0 per exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dusp12 import enzyme
from runs.contributions.l08_lsg1 import particle
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class StalkCompletion(Component):
    source = (
        "Assume unit-input delays of 1 T as for DDX55 export. Buffer "
        "export machinery and P1/P2 supply. Allow rapid MRTO4 reimport."
    )
    rpl12: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    dusp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mrto4: Stock = reads_amount(U)
    p0: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    transport = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    transit = cycle(rate=transport * precursor * rpl12,
                    per_cycle=[move(1, precursor, exported), spend(1, rpl12)])
    displace = cycle(rate=capture * exported * dusp,
                     per_cycle=[move(1, exported, held), spend(1, dusp), form(1, mrto4)])
    exchange = cycle(rate=release * held * p0,
                     per_cycle=[move(1, held, ready), spend(1, p0), form(1, dusp)], publish_extent=True)


rpl12, precursor, mrto4 = (cell.stock(nucleus, name, U) for name in (
    "nuclear_rpl12", "nmd3_mrto4_before_ul11", "returned_mrto4",
))
exported, held, p0 = (cell.stock(cytosol, name, U) for name in (
    "nmd3_mrto4_ul11", "nmd3_dusp12_ul11", "free_rplp0",
))
parts: tuple[Component, ...] = (
    StalkCompletion(rpl12=rpl12, precursor=precursor, exported=exported, dusp=enzyme,
                    held=held, mrto4=mrto4, p0=p0, ready=particle),
    Access(pool=enzyme).named("dusp12_access"),
    *(rule for stock, label in ((rpl12, "rpl12"), (p0, "rplp0")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional free subunit arrival."),
        degradation(stock, 0.1 / T, source="Borrow free RPL11 loss without mapping hepatocyte hours."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (rpl12, precursor, mrto4, exported, held, p0)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_rpl12 = measured_lifetime("RPL12", rpl12)
parts = life_rpl12.renew(parts)
start.update(life_rpl12.start)

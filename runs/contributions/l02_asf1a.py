"""CPX-26609. PMID 34819355 supports binding of dimeric sNASP
to preloaded ASF1A:H3.1:H4 in vitro. Select one occupied position
per dimer as a limiting case. Allow release before handoff to CAF-1
via p60 (human binding experiments, PMID 16980972). Restrict this
cohort to H3.1. Do not imply that ASF1A always supplies CAF-1.

At fixed H3.1-H4 input the ASF1A branch competes with ASF1B for
histones and empty CAF-1. Track the existing CAF-1 deposition flux
to K9-free H3. Count two NASP, one ASF1A and one H3-H4 in shielded.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_asf1b import dimer, empty, loaded
from runs.contributions.l02_nasp import pair, NaspShield
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AsfOneALoading(Component):
    source = "Assume equal ASF1A and ASF1B 1/(U T) capture and transfer scales."
    factor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    caf: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * factor * cargo,
                 per_cycle=[move(1, factor, held), spend(1, cargo)])
    handoff = cycle(rate=transfer * held * caf,
                    per_cycle=[move(1, held, factor), move(1, caf, product)], publish_extent=True)


free, held, shielded = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_asf1a", "asf1a_h31_h4", "snasp_pair_asf1a_h31_h4",
))
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("soluble_h31_partition"),
    Access(pool=free).named("asf1a_free_access"),
    Access(pool=held).named("asf1a_loaded_access"),
    Access(pool=pair).named("snasp_pair_access"),
    AsfOneALoading(factor=free, cargo=dimer, held=held, caf=empty, product=loaded),
    NaspShield(core=held, partner=pair, bound=shielded, off=0.5 / T).named("snasp_asf1a"),
    synthesis(free, 0 * U / T, source="Conditional nuclear ASF1A delivery."),
    degradation(free, 0.1 / T, source="Borrow ASF1B mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_asf1a = measured_lifetime("ASF1A", free)
parts = life_asf1a.renew(parts)
start.update(life_asf1a.start)

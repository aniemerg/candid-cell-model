"""R-HSA-8956045. Select nuclear CRL4A-DCAF13, COMMDs:CCDC22
and DCUN1D4. Assume the fully assembled input can form reversibly
from idle modified ligase. Compare SUV39H1 tagging and nuclear
CAND1 release at matched COP9 supply. Each decorated state retains
all CRL subunits and both cofactor units. Only the first two retain
NEDD8. Occupied also holds COP9. Share the signalosome. Hepatocyte
COPS4 totals cannot establish assembled nuclear abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cand1_cul4 import support, displaced
from runs.contributions.l09_cops5 import CullinRecovery, csn, mature
from runs.contributions.l09_dcaf13 import ligase
from runs.contributions.l09_dcun1d4 import factor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class NuclearSupport(Component):
    source = (
        "Assume cooperative cofactor binding at unit inputs over 1 T, "
        "release 0.5/T. After hydrolysis retain COMMDs:CCDC22 and "
        "return DCUN1D4 at 0.5/T. Borrow SCF 1 T transit for free COP9 "
        "and released NEDD8, leaving transport costs implicit."
    )
    active: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    joined: Stock = reads_amount(U)
    recovered: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    modifier: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    assemble = cycle(rate=binding * active * support * factor,
                     per_cycle=[move(1, active, joined), spend(1, support), spend(1, factor)])
    release = cycle(rate=off * joined,
                    per_cycle=[move(1, joined, active), form(1, support), form(1, factor)])
    detach = cycle(rate=off * recovered, per_cycle=[move(1, recovered, scaffold), form(1, factor)])
    enter = flow(source=cyt, target=nuclear, rate=transit * cyt)
    leave = flow(source=nuclear, target=cyt, rate=transit * nuclear)
    return_modifier = flow(source=modifier, target=recycled, rate=transit * modifier)


class NuclearRecovery(CullinRecovery):
    source = (
        "doi:10.1038/nature13566. Require assembled COPS5-containing "
        "signalosome. Borrow CUL5 encounter 1/(U T) and cleavage 1/T "
        "with water buffered, release one mature nuclear NEDD8."
    )


enzyme, joined, occupied, recovered, modifier = states = tuple(cell.stock(nucleus, name, U) for name in (
    "nuclear_cop9", "nedd8_crl4a_dcaf13_commd_dcun1d4", "cop9_crl4a_dcaf13_commd_dcun1d4",
    "crl4a_dcaf13_commd_dcun1d4", "nuclear_cop9_released_nedd8",
))
parts: tuple[Component, ...] = (
    NuclearSupport(active=ligase, support=support, factor=factor, joined=joined, recovered=recovered,
                   scaffold=displaced, cyt=csn, nuclear=enzyme, modifier=modifier, recycled=mature),
    NuclearRecovery(enzyme=enzyme, substrate=joined, bound=occupied, recovered=recovered, modifier=modifier),
    Access(pool=ligase).named("crl4a_dcaf13_access"),
    Access(pool=joined).named("nedd8_crl4a_dcaf13_access"),
    Access(pool=enzyme).named("nuclear_cop9_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

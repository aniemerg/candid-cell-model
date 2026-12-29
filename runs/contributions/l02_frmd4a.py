"""Q9P2Q2. Can a nascent junction divert CYTH1 from ARF5 exchange?

PMID 20080746 epithelial assembly motivates Par3-FRMD4A-cytohesin-1
recruitment. Assume each JAM-docked PAR3 presents one scaffold site,
and select membrane CYTH1 already associated with one PIP3. Restrict
its local client to ARF6 as a spatial hypothesis. Return all partners
by reverse dissociation before PAR3 handoff. The 8240 total copies
in hepatocytes (PMID 35579278 EV2 Tab3) do not specify this fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cyth1 import local, mobile, active, gdp, gtp
from runs.contributions.l01_pard3 import docked
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class JunctionAdaptor(ProteoglycanRetention):
    source = "Match docked PAR3 capture and 2 T residence for both contacts."


class JunctionArfSix(Component):
    source = "Use CYTH1 turnover at unit GTP and 1 U substrate half-scale with local ARF6."
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(2 / (U * T), nonnegative=True)
    load = cycle(rate=turnover * gef * donor * resting / (1 * U + resting),
                 per_cycle=[move(1, resting, switched), move(1, donor, released)], publish_extent=True)


free, pair, assembled = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_frmd4a", "jam_par3_frmd4a", "jam_par3_frmd4a_cyth1_pip3",
))
parts: tuple[Component, ...] = (
    Access(pool=free).named("frmd4a_access"),
    Access(pool=pair).named("par3_frmd4a_access"),
    Access(pool=local).named("surface_cyth1_access"),
    Access(pool=mobile).named("mobile_arf6_access"),
    JunctionAdaptor(core=docked, partner=free, bound=pair, off=0.5 / T).named("frmd4a_dock"),
    JunctionAdaptor(core=pair, partner=local, bound=assembled, off=0.5 / T).named("frmd4a_cyth1"),
    JunctionArfSix(gef=assembled, resting=mobile, switched=active, donor=gtp, released=gdp),
    synthesis(free, 0 * U / T, source="Conditional epithelial FRMD4A input."),
    degradation(free, 0.05 / T, source="Borrow free CYTH1 20 T lifetime."),
)
# Vary FRMD4A at fixed ARF5 and ARF6 supply. Compare AP2 engagement
# and beta1 uptake. Both contacts retain JAM, PAR3 and FRMD4A.
# Only assembled retains CYTH1 and PIP3, with one GDP out per GTP in.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

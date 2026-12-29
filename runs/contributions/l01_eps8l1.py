"""Q8TE68 and Q07889. Route membrane SOS1 to Rac exchange.

PMID 14565974 reports EPS8L1 support of the ABI1:SOS1 Rac pathway
and ruffling in fibroblasts. Resolve ABI1 docking followed by capture
of SOS1 at a PI3K-permissive membrane. Assume this fraction cannot
concurrently reload Ras. Use PIP3 as a nondepleting PI3K signal with
permissive accessory proteins. No new Ras or Rac hydrolysis.

At fixed SOS1 vary EPS8L1 and compare NRAS reload, WAVE2 assembly
and RAC1-driven FMNL1 recruitment. Both contacts retain one EPS8L1
and ABI1, only the second retains SOS1. Exchange releases one GDP
and retains one GTP on RAC1. Use the shared ABI1 and RAC1 pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_brk1 import abi
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_nras import gef
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EpsAdaptor(TransContact):
    source = "Assume sequential encounters 1/(U T) with 2 T residence at each step."


class SosRac(Component):
    source = (
        "Assume 1/T maximal turnover per assembled SOS1 and unit "
        "midpoints for PIP3, GDP-loaded Rac and donor GTP. Compare "
        "relative partition only. Free SOS1 turnover remains l11_nras."
    )
    complexed: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    capacity = turnover * complexed * lipid / (1 * U + lipid)
    reload = cycle(rate=capacity * resting / (1 * U + resting) * donor / (1 * U + donor),
                   per_cycle=[move(1, resting, activated), move(1, donor, released)], publish_extent=True)


free, pair, held = states = tuple(cell.stock(cytosol, label, U) for label in (
    "available_eps8l1", "eps8l1_abi1", "eps8l1_abi1_sos1",
))
parts: tuple[Component, ...] = (
    EpsAdaptor(receptor=free, sites=abi, occupied=pair).named("eps8l1_abi1_capture"),
    EpsAdaptor(receptor=pair, sites=gef, occupied=held).named("eps8l1_sos1_capture"),
    Access(pool=pair).named("eps8l1_pair_access"),
    Access(pool=gef).named("membrane_sos1_access"),
    SosRac(complexed=held, lipid=pip3, resting=inactive, activated=rac, donor=gtp, released=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

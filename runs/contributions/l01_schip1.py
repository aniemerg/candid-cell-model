"""PMID 25950943, CK2-dependent ankyrin G association in
hippocampal neurons. PMID 27979964, Kv7.2/3 association and
nodal organization. In the axonal cohort compare NrCAM capture
and localized M-current at fixed ANK3 with variable SCHIP1.

Each filled site holds one ANK3 and one marked IQCJ-SCHIP1.
Each recruited channel retains two KCNQ2 and two KCNQ3. Sum
mobile and recruited potassium efflux. No conductance change.
"""
from cellmodel import Component, Quantity, Stock, U, flow, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_ank3 import ank3
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, active, atp_c, adp_c
from runs.contributions.l08_kcnq3 import route, surface, potassium_in, potassium_out, pip2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SchipPriming(CadherinTailTransfer):
    source = (
        "Resolve one limiting CK2 transfer on an otherwise primed "
        "tail in a short pulse. Borrow cytosolic CK2 1/T at unit "
        "kinase and saturating ATP with half response at 1 U ATP."
    )


class AxonalContact(SkaPairing):
    source = (
        "Assume ordered reversible assembly with one channel per "
        "available adaptor, preserving separate ankyrin and channel "
        "contacts. Use 1/(U T) association and 2 T contact lifetime."
    )


class RetainedMChannel(Component):
    source = "Preserve l08_kcnq3 outward drive and PIP2 sensitivity at the node."
    channel: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    efflux = flow(source=inside, target=outside,
                  rate=route.permeability * channel * inside * lipid / (route.half + lipid),
                  publish_total=True)


free, marked, pair, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "axonal_iqcj_schip1", "ck2_iqcj_schip1", "ank3_iqcj_schip1", "ank3_iqcj_schip1_kv72_73",
))
parts: tuple[Component, ...] = (
    SchipPriming(kinase=active, before=free, after=marked, atp=atp_c, adp=adp_c),
    AxonalContact(first=ank3, second=marked, pair=pair).named("ank3_schip1_capture"),
    Access(pool=pair).named("ank3_schip1_access"),
    AxonalContact(first=pair, second=surface, pair=held).named("schip1_kv7_retention"),
    RetainedMChannel(channel=held, inside=potassium_in, outside=potassium_out, lipid=pip2),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

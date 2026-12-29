"""Connect SUMO1-dependent p300 repression to mobile HDAC6.

Reactome R-HSA-3899291. PMID 12718889 reports HDAC6 binding to
SUMO-modified CRD1 in vitro and relief of repression with a SUMO
protease. Represent first occupancy among two sites. Treat modified
p300 as temporarily outside the coactivation pool used by RORA and
ESR1. HDAC6 retention prolongs this interval by delaying editing.
This approximates regulatory partition, without changing intrinsic
acetyltransferase activity or assigning a histone target to HDAC6.

Compare equal UBC9 loading with HDAC6 capture on and off. The complex
counts once each toward p300, SUMO1 and HDAC6. Capture can reduce
mobile tubulin deacetylase. Existing free pools own replacement.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_hdac6 import mobile
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_cbpsum import CBPTransfer, CBPEditing, DaxxCapture
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l10_senp import senp2
from runs.nuclear_inventory import cell, nucleus


class HDAC6Shuttle(Component):
    source = (
        "PMID 22778253 supports importin-dependent HDAC6 entry. Assume "
        "permissive import and 10:1 cytosolic bias at equilibrium without "
        "capture. Effective rates absorb transport factors and acetylation."
    )
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    entry = parameter(0.05 / T, nonnegative=True)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    inward = flow(source=cyt, target=nuc, rate=entry * cyt)
    outward = flow(source=nuc, target=cyt, rate=exit_rate * nuc)


class P300Transfer(CBPTransfer):
    source = "R-HSA-3899291. Match CBP transfer at 1/(U T)."


class P300Editing(CBPEditing):
    source = "PMID 12718889. Borrow SENP2 identity and 1/(U T) from CBP as a proxy."


class HDAC6Capture(DaxxCapture):
    source = "PMID 12718889. Borrow CBP partner exchange, 1/(U T) association and 2 T residence."


nuclear = cell.stock(nucleus, "mobile_hdac6", U)
modified = cell.stock(nucleus, "sumo1_ep300", U)
bound = cell.stock(nucleus, "sumo1_ep300_hdac6", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nuclear, modified, bound)}
parts: tuple[Component, ...] = (
    HDAC6Shuttle(cyt=mobile, nuc=nuclear),
    RemodelerAccess(pool=nuclear).named("nuclear_hdac6_access"),
    RemodelerAccess(pool=modified).named("sumo1_ep300_access"),
    P300Transfer(loaded=charged, spent=free, reader=p300, modified=modified),
    P300Editing(enzyme=senp2, conjugate=modified, restored=p300, sumo=released),
    HDAC6Capture(scaffold=modified, partner=nuclear, assembled=bound),
)

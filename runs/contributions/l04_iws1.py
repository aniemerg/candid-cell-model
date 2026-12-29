"""PMIDs 17234882 and 19141475 support an IWS1:SPT6 complex
with phosphorylated Pol II CTD and REF1/ALY recruitment. Represent
this route as additional capture by an ALY-bearing TREX scaffold
during the late cotranscriptional window of l04_trex_loading.
Use productive labelled CTD as a proximity signal as in l07_setd2.
No additional CTD phosphorylation or gene-specific mark required.

At matched SPT6 and CBC-Am cargo vary IWS1 for available TREX,
SRRT partition and TAP loading. Each delivery transfers one TREX
and one CBC-RNA to the existing bound state, preserving the
IWS1:SPT6 pair until dissociation. No extra elongation flux.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_trex_loading as t
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l07_cdk13 import labelled
from runs.nuclear_inventory import cell, nucleus


class IwsDelivery(Component):
    source = (
        "Assume 1 U CTD half-response, additional capture at basal "
        "TREX scale for unit pair and saturating label. Borrow the "
        "same eligible RNA fraction. No measured kinetic constants."
    )
    pair: Stock = reads_amount(U)
    ctd: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    assist = parameter(1 / (U * U * T), nonnegative=True)
    deliver = cycle(
        rate=t.recruitment.eligible * assist * pair * cargo * scaffold * ctd / (1 * U + ctd),
        per_cycle=[move(1, cargo, loaded), spend(1, scaffold)], publish_extent=True,
    )


free, spt, pair = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_iws1", "free_supt6h", "iws1_spt6",
))
parts: tuple[Component, ...] = (
    # Borrow 1 T encounter at unit partners and 2 T residence.
    CapPartner(cap=free, partner=spt, occupied=pair, association=1 / (U * T)).named("iws1_spt6"),
    IwsDelivery(pair=pair, ctd=labelled, scaffold=t.free, cargo=t.cbc.bound, loaded=t.bound),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

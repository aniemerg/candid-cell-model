"""MAR07641. With a renal D-aspartate pulse, compare DDO ammonium
and catalase demand as PXMP2 access varies. DDO already accounts for
reoxidation of bound FADH2 by oxygen. No free FADH2 release. Count
one C4 unit across both D pools, oxaloacetate and downstream products.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_ddo import substrate
from runs.contributions.l08_eaat3_asp import d_in
from runs.contributions.l08_pxmp2_ketone import KetonePore, pore
from runs.contributions.l09_turnover import Access


class AspartatePore(KetonePore):
    source = (
        "PMID 19352492 mouse PXMP2 small solute permeability. Assume "
        "human D-aspartate passage in the low-load limit. Borrow "
        "acetoacetate 0.25/(U T), equal effective volumes and negligible "
        "voltage. No stereospecific pore selectivity inferred."
    )


route = AspartatePore(channel=pore, local=substrate, cyt=d_in)
parts: tuple[Component, ...] = (route, Access(pool=substrate).named("peroxisomal_d_aspartate_access"))
start: dict[Stock, Quantity] = {}

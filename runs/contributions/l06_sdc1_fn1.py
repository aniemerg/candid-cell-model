"""Compare TGM2 incorporation and SDC1 availability to collagen as
mobile fibronectin changes. Include one FN equivalent in the bound
surface cohort. Keep already crosslinked matrix outside this route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc1 import InterstitialHSContact, surface
from runs.contributions.l10_tgm2 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanFnCapture(InterstitialHSContact):
    source = (
        "Reactome 99 R-HSA-2731141 PMID 2963012 fibronectin contact. "
        "Assume one accessible heparin-binding region per mobile FN1 "
        "equivalent, excluding washout, FBLN2 and transglutamination "
        "during surface residence. Borrow SDC1-collagen 1/(U T) "
        "association and 2 T residence. No direct integrin exclusion "
        "on incorporated fibronectin assumed."
    )


bound = cell.stock(cytosol, "sdc1_mobile_fn1", U)
parts: tuple[Component, ...] = (SyndecanFnCapture(receptor=surface, matrix=free, bound=bound),)
start: dict[Stock, Quantity] = {bound: 0 * U}

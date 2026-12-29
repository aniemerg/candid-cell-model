"""Direct vitronectin capture precedes integrin engagement in this
limited comparison. Follow PAI-1 binding and alphaVbeta5 uptake as
the available syndecan cohort changes. Count one vitronectin per
contact and one matching surface core including its tail.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_sdc1 import InterstitialHSContact, surface
from runs.contributions.l02_sdc2 import tail as second
from runs.contributions.l02_vtn import vtn
from runs.contributions.l06_sdc4_actn1 import tail as fourth
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanVitronectin(InterstitialHSContact):
    source = (
        "R-HSA-2731122 PMID 14681059. Choose HS-bearing ectodomains "
        "on the existing accessible SDC1, SDC2 and SDC4 cores. Assume "
        "one shared matrix footprint and release before tail engagement "
        "or integrin access. No shared epitope implied. Borrow SDC1 "
        "collagen 1/(U T) capture and 2 T residence across isoforms."
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
contacts = {}
for label, receptor in (("sdc1", surface), ("sdc2", second), ("sdc4", fourth)):
    bound = cell.stock(cytosol, label + "_vitronectin_patch", U)
    contacts[label] = bound
    parts += (SyndecanVitronectin(receptor=receptor, matrix=vtn, bound=bound).named(label + "_vitronectin"),)
    start[bound] = 0 * U

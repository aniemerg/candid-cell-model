"""Compare glycochenodeoxycholate formation with and without ACOT8
at fixed peroxisomal ester and glycine. Only BAAT consumes glycine.
Both routes release one local CoA which feeds back on ACOT8. Retain
the free acid locally pending an export route to cytosolic SULT2A1.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_baat import cheno, peroxisome
from runs.contributions.l06_acot8 import active, coa
from runs.contributions.l12_acot8 import ThioesterHydrolysis
from runs.nuclear_inventory import cell


class ChenodeoxycholoylHydrolysis(ThioesterHydrolysis):
    source = (
        "Human-GEM MAR01718 RHEA:31512 chemistry. Use the peroxisomal "
        "location of O14734 and BAAT. UniProt O14734 assigns bile "
        "acid esters by similarity. Borrow l12_acot8 mouse PTE-2 "
        "feedback direction (PMID 11673457), assumed 1 U CoASH half "
        "effect and 1/(U T) dilute activity at low total ester load. "
        "Buffer water and protons."
    )


acid = cell.stock(peroxisome, "chenodeoxycholate", U)
parts: tuple[Component, ...] = (
    ChenodeoxycholoylHydrolysis(enzyme=active, substrate=cheno, acid=acid, coa=coa),
)
start: dict[Stock, Quantity] = {acid: 0 * U}

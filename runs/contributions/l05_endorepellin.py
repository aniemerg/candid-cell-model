"""R-HSA-4088220 PMID 15240572 and doi:10.1111/FEBS.12164.
Endothelial endorepellin can contact VEGFR2 via LG1/2 and alpha2beta1
via LG3 simultaneously. Follow a surface encounter where KDR is
either absent or already bound, preserving existing VEGFA occupancy
until integrin release. Count one domain V, one receptor pair and
one talin per contact plus KDR or KDR with VEGFA where indicated.
Borrow isolated LG3 kinetics for exposed LG3 on intact domain V.
Compare collagen IV and isolated LG3 contact as KDR occupancy varies.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_hspg2 import LgThreeContact, alpha2
from runs.contributions.l06_endorepellin import fragment, held, ternary
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WholeDomainContact(LgThreeContact):
    source = __doc__ + LgThreeContact.source


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, ligand in (("alone", fragment), ("kdr", held), ("kdr_vegfa", ternary)):
    contact = cell.stock(cytosol, "endorepellin_alpha2_beta1_talin_" + label, U)
    start[contact] = 0 * U
    parts += (
        WholeDomainContact(receptor=alpha2, matrix=ligand, bound=contact).named(
            "intact_endorepellin_integrin_" + label
        ),
    )

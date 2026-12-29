"""R-HSA-3781023. Vary free PPP1R3C at fixed active GYG1-GYS1.
Compare PP1 recruitment and access of malin-laforin to bound PTG.
Count the bound state as one PTG and one functional synthase complex.
Only pre-existing granules here. The G4G7 primer is a distinct cohort.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_ptg_gyg1 import (
    GranulePTGCapture, GranulePTGTransfer, ptg, ligase, donor, tagged,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_glycogen import complex_gys1, GlycogenExtension, udp_glucose, glycogen, udp
from runs.contributions.l10_glucan_phosphate import GlucanSideReaction, marked, ump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleExtension(GlycogenExtension):
    source = (
        "PMIDs 9045612 and 18070875, PTG interaction and turnover. "
        "One effective PTG site per GYG1-GYS1 tetramer. Assume "
        "unchanged 0.5/(U T) dilute activity and rare phosphate "
        "transfer while occupied. Capture at 1/(U T), residence "
        "2 T unless tagged as for G4G7. Restrict AMPK access, PP1 "
        "assembly and synthase clearance to separated partners during "
        "this pulse. No direct allosteric effect assigned."
    )


held = cell.stock(cytosol, "ptg_gyg1_gys1_active", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("ptg_gys1_access"),
    GranulePTGCapture(inhibitor=ptg, partner=complex_gys1, bound=held).named("ptg_gys1_capture"),
    GranulePTGTransfer(enzyme=ligase, held=held, granule=complex_gys1, donor=donor,
                       tagged=tagged).named("ptg_gys1_tag"),
    GranuleExtension(active=held, donor=udp_glucose, residues=glycogen, released=udp),
    GlucanSideReaction(enzyme=held, donor=udp_glucose, product=marked,
                       released=ump).named("ptg_glucan_phosphate"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

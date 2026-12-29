"""Vary collagen I delivery in a mesenchymal alpha11 pulse. Compare
paxillin marking and free collagen for extracellular processing.
Count one alpha11beta1, talin, collagen contact and FAK/Src unit
in each occupied state. One ATP transfers each paxillin phosphate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cass4 import AdhesionCapture
from runs.contributions.l02_itga11 import adhesion
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_met_pxn import enzyme, pxn, single, double, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CollagenRelay(AdhesionCapture):
    source = (
        "PMC6814791, human alpha11 tail supports adhesion-dependent "
        "FAK activity on collagen I. Approximate activation as recruitment "
        "of competent FAK/Src to an intact talin-linked contact. Pool "
        "Y397 priming into prior competence. Borrow CASS4 association "
        "1/(U T), 2 T dwell and local paxillin transfer rates. Require "
        "kinase release before collagen loss, without direct tail binding."
    )


held = cell.stock(cytosol, "itga11_collagen_talin_fak_src", U)
parts: tuple[Component, ...] = (
    Access(pool=adhesion).named("alpha11_collagen_adhesion_access"),
    CollagenRelay(adapter=adhesion, kinase=enzyme, active=held, free=pxn,
                  once=single, twice=double, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {held: 0 * U}

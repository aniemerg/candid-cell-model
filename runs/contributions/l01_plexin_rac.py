"""R-HSA-399941, PMID 15187088 supports active Rac binding to
Plexin-A1. Follow the marked SEMA3A:NRP1:FES receptor cohort.
Compare receptor-associated CRMP2 and ARMUS-accessible RAC1 as
FARP2 exchange changes. Include the new complex in receptor,
bound phosphate, FES and GTP-RAC1 totals, with no GTP hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_fes_plexin import marked
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_armus import rac
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PlexinRacContact(SkaPairing):
    source = (
        "Assume one GTP-RAC1 per signaling receptor unit. Test a "
        "sequential limit requiring release before CRMP2 capture. "
        "Match CRMP2 1/(U T) association and 2 T residence. No direct "
        "RAC1 enhancement of Rap hydrolysis assumed (PMID 22253263)."
    )


bound = cell.stock(cytosol, "fes_liganded_phospho_plxna1_rac1_gtp", U)
parts: tuple[Component, ...] = (
    PlexinRacContact(first=marked, second=rac, pair=bound),
    Access(pool=marked).named("marked_plxna1_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

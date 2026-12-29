"""MAR04459. Vary PXMP2 at equal SCPx activity and follow the
allocation of ACSS2 sites to acetate versus propionate. Count C3
as peroxisomal free acid, cytosolic free acid, occupied ACSS2 or
cytosolic propionyl-CoA after ACOT8 release. CoA stays local.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_propionate import acid as local
from runs.contributions.l08_pxmp2_ketone import KetonePore, pore
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyladenylate import acid


class PropionateExchange(KetonePore):
    source = (
        "PMID 19352492 small-solute permeability in mouse peroxisomes. "
        "Assume human propionate passage between the acetate and "
        "acetoacetate cases, borrowing 0.25/(U T) effective pore "
        "permeability, equal reference volumes and zero potential."
    )


route = PropionateExchange(channel=pore, local=local, cyt=acid)
parts: tuple[Component, ...] = (route, Access(pool=acid).named("cytosolic_propionate_access"))
start: dict[Stock, Quantity] = {}

"""P46937. Compete for unpartnered TEAD1 before YAP1 loading.

doi:10.1038/cr.2014.10 supports competition with YAP. PMC5522454
Fig 6 reports TDU2-dependent TEAD1 association and reporter repression
in human cells. Restrict to a single effective TDU2 contact. Extrapolate
to the optional adherent smooth muscle pulse of l01_pdlim7. No general
claim about other TEAD paralogs, multimers or corepressor action on DNA.

Start with unpartnered TEAD1 and no competent complexes. Vary VGLL4
at fixed imported YAP. Count one TEAD1 across free, held, competent
and SLC1A5-bound forms. Delayed YAP loading can reduce early ASCT2
precursor delivery while leaving YAP available for WBP2 capture.
Do not dissociate generic competent TEAD1 into an assumed YAP cohort.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pdlim7 import tead
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class VgllContact(BAF45Binding):
    source = (
        "Assume stable VGLL4 supply over one pulse, matching nuclear YAP "
        "capture at 1/(U T) and TEAD1 promoter residence at 2 T."
    )


vgll4 = cell.stock(nucleus, "free_vgll4", U)
held = cell.stock(nucleus, "tead1_vgll4", U)
parts: tuple[Component, ...] = (
    VgllContact(scaffold=tead, partner=vgll4, assembled=held),
    RemodelerAccess(pool=tead).named("unpartnered_tead1_access"),
)
start: dict[Stock, Quantity] = {vgll4: 0 * U, held: 0 * U}

"""R-HSA-9926481 and PMID 33438577. Borrow repression sign from
melanocytic cell line data only for an optional ITGA2-competent
cohort (0.001 U sites as for CDH1). Compare collagen attachment and
alpha11 delivery across MITF inputs at fixed ER beta1. Each site
holds at most one MITF dimer. Count a beta1 and alpha2 from ER
pairing through adhesion, and one coat unit in loaded only.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l02_col22a1 import receptor
from runs.contributions.l05_mitf import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free as coat
from runs.contributions.l12_itga11_export import CollagenReceptorAssembly, beta
from runs.contributions.l12_mitf_cdh1 import MitfContact
from runs.contributions.l12_mitf_edil3 import Edil3Basal, Edil3Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


# As for EDIL3, occlude basal output while bound and lump ER entry
# into folding. Borrow beta1 assembly before export from PMC3085436
# with the alpha11 association scale of 1/(U T).
vacant, bound, rna = (cell.stock(nucleus, "itga2_" + name, U)
                      for name in ("vacant", "mitf", "rna"))
message, inactive, engaged, precursor, alpha, dimer, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "itga2_mrna", "itga2_short_tail", "itga2_ribosomes", "new_itga2", "er_itga2",
        "er_itga2_itgb1", "copii_itga2_itgb1", "outbound_itga2_itgb1", "golgi_itga2_itgb1",
    )
)
parts: tuple[Component, ...] = (
    MitfContact(free=free, vacant=vacant, bound=bound,
                opened=ac.opened, closed=ac.closed).named("mitf_itga2_binding"),
    Edil3Basal(vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
               actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna).named("itga2_basal"),
    Edil3Delivery(rna=rna, message=message, precursor=precursor, product=alpha).named("itga2_folding"),
    tr.MessageDecay(message=message, inactive=inactive).named("itga2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_itga2"),
    Access(pool=alpha).named("er_itga2_access"),
    degradation(alpha, 0.05 / T, source="Match unpaired ER beta1 lifetime."),
    CollagenReceptorAssembly(alpha=alpha, beta=beta, dimer=dimer).named("itga2_pairing"),
    Budding(cargo=dimer, capacity=coat, loaded=loaded, outbound=outbound, arrived=golgi).named("itga2_export"),
    SurfaceDelivery(arrived=golgi, exposed=receptor).named("itga2_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (vacant, bound, rna, *states)}

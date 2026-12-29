"""Free EP300 competes with CREBBP for a finite nuclear donor pulse.

Reactome R-HSA-3662335 and recombinant human p300 mononucleosome
assays (JBC S0021925819882200) support all four histones. Choose one
position per histone, including preferred H3K18 and H4K8. Count H2AK5
separately from K119 ubiquitination, with no inferred co-occurrence.
Use the downstream H3K18ac reader route already active for CREBBP.

At 0.5 U shared donor compare free and AUTS2-sequestered p300.
Sequestration shifts p300 toward the existing buffered K27 route.
It leaves more donor for CREBBP and can change the balance of K18
and K27 recruitment to YEATS4. Donor loss equals summed transfer
extents across both writers. No new p300 or donor supply.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_k18 as k, l07_cbptails as cbp, l05_pcaf989 as pcaf
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EP300Transfer(k.K18Writing):
    source = (
        "R-HSA-3662335. Borrow CREBBP dilute activity of 0.3/(U² T) for "
        "each representative position. Histone tetramer kinetics vary with "
        "limiting substrate (PMID 23862699), so these equal effective "
        "rates are provisional for the shared nucleosome pool."
    )


k5 = cell.stock(nucleus, "h2ak5_free", U)
k5ac = cell.stock(nucleus, "h2ak5_ac", U)
start: dict[Stock, Quantity] = {k5: 4 * U, k5ac: 0 * U}
targets = (
    ("h2ak5", k5, k5ac), ("h2bk12", cbp.k12, cbp.k12ac),
    ("h3k18", k.k18, k.k18ac), ("h4k8", pcaf.h4, pcaf.h4ac),
)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=k.k18).named("h3k18_access"),
    RemodelerAccess(pool=cbp.k12).named("h2bk12_access"),
    *(EP300Transfer(
        enzyme=p300, acceptor=site, marked=product, donor=k.donor, coa=k.coa,
    ).named("ep300_" + label) for label, site, product in targets),
)

"""Conditional muscle-like nuclear PGC-1alpha cohort.

R-HSA-1592244 assigns two ATP to PPARGC1A phosphorylation, inferred
from mouse. PMID 20197054 supports AMPK-dependent SIRT1 deacetylation
in muscle. Model only the primed component, with one tracked acetyl
group per substrate. Phosphate remains on both product forms. The
new cohort excludes preassembled l07_arntl partner sets. The SIRT1
reaction competes directly with H4K16 for NAD and supplies NAMPT.
No automatic production of mitochondria.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l07_sirt1 as s
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_ampk import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus


class CoactivatorPriming(Component):
    source = (
        "Assume rapid nucleocytosolic exchange of active AMPK and "
        "adenylates. Use l10_ampk alpha1-beta1-gamma2 as a proxy, "
        "borrowing AMP activation and half the synthetic single-site "
        "rate for an effective two-transfer cycle at low substrate."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    activity = parameter(0.2 / (U * U * T), nonnegative=True)
    prime = cycle(
        rate=activity * kinase * atp * client * (1 + 9 * signal / (signal + 0.5 * U + atp)),
        per_cycle=[move(2, atp, adp), move(1, client, primed)],
        publish_extent=True,
    )


class CoactivatorDeacetylation(s.H4K16Turnover):
    source = "Assume H4K16 turnover scale of 0.5/(U² T) for one PGC-1alpha acetyl site."


acetyl = cell.stock(nucleus, "acetyl_ppargc1a", U)
primed = cell.stock(nucleus, "acetyl_ppargc1a_2p", U)
product = cell.stock(nucleus, "deacetyl_ppargc1a_2p", U)
priming = CoactivatorPriming(
    kinase=active, client=acetyl, primed=primed, atp=atp_c, adp=adp_c, signal=amp,
)
erase = CoactivatorDeacetylation(
    enzyme=s.sirt1, modified=primed, available=product, cofactor=s.nad,
    released=s.nicotinamide, acetyl_product=s.acetyl_adpr,
)
# Many routes spend the active coactivator: the NRF1, GABPA, PERM1,
# TFAM, TFB1M, TFB2M, SIRT3, CPT1A and ACOX1 promoters, the ERRalpha
# locus and, with this change, the RUNX2 distal promoter of
# l04_runx2_esrra. Its one allocation policy belongs here, with the
# declaration and start.
parts: tuple[Component, ...] = (priming, erase, Access(pool=product).named("deacetyl_ppargc1a_2p_access"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (acetyl, primed, product)}

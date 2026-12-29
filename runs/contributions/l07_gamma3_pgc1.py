"""Gamma3 regulates AMPK, with alpha2 performing PGC-1alpha catalysis.

OPM-Q9UGI9-Q9UBK2, PMID 17609368 (muscle). Use the optional
alpha2-beta1-gamma3 comparison trimer already present in l10_alpha2.
The beta1 choice is a proxy, not an abundance inference. Match the
gamma1 branch in basal catalysis, nuclear access and substrate sites.
At equal active equivalents compare AMP dependence of the SIRT1
substrate pulse and PPARGC1A transcription. Shared one-phosphate
intermediate allows exchange between trimers. Both are retained.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_prkaa2_pgc1 import acetyl, single, primed
from runs.contributions.l10_alpha2 import active, atp_c, adp_c


class GammaThreeTransfer(Component):
    source = (
        "PMID 26542978 Fig 7, 5 mM ATP. Approximate small direct "
        "gamma3 AMP gain by zero. Keep nucleotide-dependent protection "
        "in l10_alpha2. Borrow gamma1 basal 0.4/(U² T) per transfer."
    )
    kinase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    k = parameter(0.4 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=k * kinase * atp * client,
                     per_cycle=[move(1, client, marked), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    RemodelerAccess(pool=single).named("single_pgc1a_phosphate_access"),
    *(GammaThreeTransfer(kinase=active, client=x, marked=y, atp=atp_c,
                          adp=adp_c).named(f"pgc1a_gamma3_{i}")
      for i, (x, y) in enumerate(((acetyl, single), (single, primed)))),
)
start: dict[Stock, Quantity] = {}

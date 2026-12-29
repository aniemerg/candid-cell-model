"""R-HSA-1368140. Select the coactivated MEF2D branch in a
muscle-like pulse with permissive corepressor state. Follow the
subset of new PGC-1alpha that enters the acetylated pool before
AMPK and SIRT1. Lerin et al. Cell Metab S1550413106001537
support GCN5 acetylation. Borrow KAT2A-SAGA activity as a proxy,
without inferring the exact muscle GCN5 complex.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.contributions.l03_atp5b_promoter import RespiratoryTarget
from runs.contributions.l07_saga import saga, acetyl_coa, coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_pgc1a import product, acetyl
from runs.contributions.l12_mef2d import factor
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation


class CoactivatorRenewal(RespiratoryTarget):
    source = (
        "One MEF2D binding unit as for GLUT4 and one PGC-1alpha "
        "2P per promoter. Assume ATP5B transcription scales and "
        "one T nuclear delivery. Require an initial active pool."
    )


class CoactivatorAcetylation(Component):
    source = (
        "Borrow dilute histone transfer rate 0.3/(U² T) without "
        "histone recruitment. One acetyl equivalent matches SIRT1."
    )
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * writer * donor * acceptor,
                     per_cycle=[move(1, donor, released), move(1, acceptor, marked)], publish_extent=True)


locus = cell.stock(nucleus, "ppargc1a_promoter", U)
bound = cell.stock(nucleus, "ppargc1a_mef2d_pgc1a", U)
new = cell.stock(nucleus, "new_ppargc1a_before_acetylation", U)
message, inactive, engaged, precursor = (
    cell.stock(cytosol, "ppargc1a_" + name, U) for name in ("mrna", "inactive", "ribosomes", "precursor")
)
parts: tuple[Component, ...] = (
    CoactivatorRenewal(factor=factor, coactivator=product, locus=locus, bound=bound,
                       message=message, precursor=precursor, imported=new),
    Access(pool=factor).named("mef2d_access"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_ppargc1a"),
    tr.MessageDecay(message=message, inactive=inactive).named("ppargc1a_decay"),
    CoactivatorAcetylation(writer=saga, donor=acetyl_coa, acceptor=new, marked=acetyl, released=coa),
    degradation(product, 0.05 / T, source="Assume 20 T active free lifetime. Protect promoter complexes."),
)
# Vary donor at fixed MEF2D. Count one free CoA per entry into
# priming and one sequestered coactivator per occupied promoter.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (locus, bound, new, message, inactive, engaged, precursor)
}

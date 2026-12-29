"""Conditional smooth muscle lineage pulse. Compare ACTA2 translation
and cofilin occupancy with different nuclear MRTF-B inputs at limiting
untagged MKL1. Include bound in the shared SRF and MRTF-B totals.
No new promoter, message decay or ATP-loading process.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l07_mkl1 import Acta2Output, SrfContact, site, message
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MrtfbContact(SrfContact):
    source = (
        "Q9ULH7 PMID 14565952 SRF coactivation and PMID 15951419 "
        "mouse cardiac neural crest smooth muscle differentiation. "
        "Assume human ACTA2 as the shared CArG output, with one "
        "coactivator per SRF site. Transfer MKL1 1/(U T) capture, "
        "0.5/T release and template output. Nuclear input already "
        "excludes actin-sequestered cofactor."
    )


free = cell.stock(nucleus, "available_mrtfb", U)
bound = cell.stock(nucleus, "acta2_srf_mrtfb", U)
parts: tuple[Component, ...] = (
    MrtfbContact(free=free, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed),
    Acta2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("mrtfb_acta2_tx"),
    Access(pool=free).named("mrtfb_access"),
    synthesis(free, 0 * U / T, source="Optional competent MRTF-B delivery."),
    degradation(free, 0.1 / T, source="Borrow free myogenin lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

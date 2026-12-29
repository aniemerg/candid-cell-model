"""Alternate endothelial input to the same CDH19 transcript.

R-HSA-9774195 and PMID 18364357 report chromatin association and
increased CDH19 RNA in human umbilical vein endothelial cells.
Represent association as effective occupancy. The observation cannot
resolve direct DNA contact, intermediates or altered RNA stability.
Select a transcriptional interpretation conditionally. No general
assignment of promoter binding to other ZC3H12A functions.

With SOX10 absent compare 0 and 0.5 U nuclear ZC3H12A at 0.001 U
competent sites. Follow CDH19 transcript and SEC61-TRAP occupancy.
Count contacts toward both nuclear factor and shared promoter totals.
The one productive state per promoter assumption avoids extra Pol II
weight and does not imply overlapping sequence recognition.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_cdh19 as locus, transcription as tx
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class EndothelialSite(locus.Cdh19Site):
    source = "PMID 18364357. Assume same accessibility and 2 T dwell as SOX10."


class EndothelialTranscript(locus.Cdh19Transcript):
    source = "PMID 18364357. Assume equal CDH19 output per occupied promoter in either context."


factor = cell.stock(nucleus, "available_zc3h12a", U)
bound = cell.stock(nucleus, "cdh19_zc3h12a", U)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    EndothelialSite(free=factor, vacant=locus.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    EndothelialTranscript(productive=ac.productive, actb=tx.actb_available,
                          aldh2=tx.aldh2_available, available=bound, message=locus.message),
    RemodelerAccess(pool=locus.vacant).named("cdh19_promoter_access"),
    RemodelerAccess(pool=factor).named("zc3h12a_access"),
    pt.synthesis(factor, 0 * U / T, source="Optional endothelial nuclear input."),
    pt.degradation(factor, 0.1 / T, source="Borrow SOX10 free 10 T lifetime."),
)

"""NKX2-5 and CAMTA2 recruitment to the finite cardiac NPPA locus.

O94983, PMID 16678093 reports ANF activation by CAMTA2 through
NKX2-5 association in cardiac studies. Model a permissive stress
state using coactivator already accessible after class II HDAC
relief. No inference of cell size. Test a single productive footprint
shared with GATA4/HAND2 as a limiting case, without claiming overlap
of DNA recognition sites.

At equal GATA4, p300 and NKX2-5 vary CAMTA2 and follow proANP export,
corin cleavage and NPR1 output. Include both new states in promoter
and NKX2-5 totals. Only induced carries CAMTA2. Reuse existing message,
ribosomes and secretion without an additional locus or peptide source.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_hand2 import CofactorCapture, NppaOutput, vacant, message
from runs.nuclear_inventory import cell, nucleus


class NkxSite(PromoterBinding):
    source = "Borrow GATA4 access to open NPPA promoter. Assume one NKX2-5 per footprint."


class CamtaCapture(CofactorCapture):
    source = (
        "Borrow HAND2 1 T unit recruitment and 2 T residence for "
        "one accessible CAMTA2. Assume occupied NKX2-5 alone silent."
    )


factor, coactivator, bound, induced = states = tuple(cell.stock(nucleus, name, U) for name in (
    "available_nkx2_5", "hdac_free_camta2", "nppa_nkx2_5", "nppa_nkx2_5_camta2",
))
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=vacant).named("nppa_promoter_access"),
    RemodelerAccess(pool=bound).named("nppa_nkx_access"),
    NkxSite(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    CamtaCapture(partner=coactivator, scaffold=bound, joint=induced),
    NppaOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=induced, message=message).named("camta2_nppa_output"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""KLF4 and ZEB2 compete at the proximal CDH1 promoter.

R-HSA-9765326, PMID 23376074 reports overlapping KLF4 and ZEB2
footprints and inverse recruitment in human epithelial cell lines.
Apply the competition to an optional epithelial pulse. Exclusion of
other factors is a coarse promoter-state assumption. Hold total site
amount fixed and vary ZEB2 relative to KLF4. Displaced KLF4 no longer
feeds transcription into the shared CDH1 export and translation route.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_foxa2 import ActivatedCadherin
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Klf4Binding(PromoterBinding):
    source = "O43474. Assume equal encounter and release coefficients for KLF4 and ZEB2."


class Klf4Output(ActivatedCadherin):
    source = "PMID 20356845. Borrow FOXA2 twofold weight for accessible KLF4-bound CDH1."


factor = cell.stock(nucleus, "free_klf4", U)
bound = cell.stock(nucleus, "cdh1_klf4", U)
parts: tuple[Component, ...] = (
    Klf4Binding(free=factor, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    Klf4Output(bound=bound, opened=ac.opened, closed=ac.closed, pol=ac.productive,
               actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna),
    RemodelerAccess(pool=factor).named("klf4_access"),
    synthesis(factor, 0 * U / T, source="Optional epithelial pulse."),
    degradation(factor, 0.1 / T, source="Borrow FOXA2 free lifetime 10 T."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}

"""Offer FOXJ2 the same CDH1 footprint used by FOXA2 and repressors.

R-HSA-9765542, PMID 30206221 (HepG2 ChIP). Extrapolate promoter
binding and direction only to an optional hepatic epithelial context.
No upstream ARHGAP9 response. At saturating FOXA2 little extra
activation is expected since the added factor can only replace
occupancy. At low FOXA2 it can increase RNA available for export.
Count each promoter once across basal and occupied states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l07_foxa2 import ActivatedCadherin, Foxa2Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Foxj2Binding(Foxa2Binding):
    source = "Q9P0K8. Assume exclusion on one effective promoter and equal FOXA2 exchange kinetics."


class Foxj2Output(ActivatedCadherin):
    source = "R-HSA-9765542. Borrow FOXA2 twofold basal weight for the FOXJ2-bound fraction."


factor = cell.stock(nucleus, "free_foxj2", U)
bound = cell.stock(nucleus, "cdh1_foxj2", U)
parts: tuple[Component, ...] = (
    Foxj2Binding(free=factor, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    Foxj2Output(bound=bound, opened=ac.opened, closed=ac.closed, pol=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna),
    RemodelerAccess(pool=factor).named("foxj2_access"),
    synthesis(factor, 0 * U / T, source="Conditional hepatic FOXJ2 pulse."),
    degradation(factor, 0.1 / T, source="Match free FOXA2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, bound: 0 * U}

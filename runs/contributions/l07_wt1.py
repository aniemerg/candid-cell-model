"""A conditional WT1-responsive CDH1 promoter cohort.

R-HSA-9767700 supports binding. The pathway groups this event with
repression, but PMID 10753894 reports activation of a human promoter
reporter and increased E-cadherin RNA in mouse fibroblasts. Use only
that positive context as an illustration of epithelial differentiation.
Direct binding to a murine response element motivates one effective
footprint. WT1 represents promoter-competent nuclear protein without
assignment to a specific splice isoform. No obligatory universal sign.

At matched Sp1 compare 0 and 0.5 U WT1. Sum occupied sites with
the existing 0.001 U CDH1 inventory. Binding replaces basal production
on those sites and competes with other activators, so increased binding
need not increase aggregate output. Follow common CDH1 RNA export,
translation and pro-cadherin delivery. No additional Pol II supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class WT1Contact(PromoterBinding):
    source = "R-HSA-9767700. Assume 1/(U T) association and 2 T residence as for ZEB2."


class WT1Template(OccupiedCadherin):
    source = "PMID 10753894. Borrow ARID1A twofold basal weight as an uncalibrated positive sign."


free = cell.stock(nucleus, "promoter_competent_wt1", U)
bound = cell.stock(nucleus, "cdh1_wt1", U)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
parts: tuple[Component, ...] = (
    WT1Contact(free=free, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    WT1Template(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna),
    RemodelerAccess(pool=free).named("wt1_promoter_access"),
    pt.synthesis(free, 0 * U / T, source="Conditional promoter-competent WT1 pulse."),
    pt.degradation(free, 0.05 / T, source="Borrow free ARID1A 20 T lifetime and bound protection."),
)

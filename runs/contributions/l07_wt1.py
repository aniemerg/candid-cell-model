"""A conditional WT1-responsive CDH1 promoter cohort.

R-HSA-9767700 supports binding. The pathway groups this event with
repression, but PMID 10753894 reports activation of a human promoter
reporter and increased E-cadherin RNA in mouse fibroblasts. Use
that positive context by default as an illustration of epithelial differentiation.
Direct binding to a murine response element motivates one effective
footprint. WT1 represents promoter-competent nuclear protein without
assignment to a specific splice isoform. No obligatory universal sign.

At matched Sp1 compare 0 and 0.5 U WT1. Sum occupied sites with
the existing 0.001 U CDH1 inventory. Binding replaces basal production
on those sites and competes with other activators, so increased binding
need not increase aggregate output. Follow common CDH1 RNA export,
translation and pro-cadherin delivery. No additional Pol II supply.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_flow, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_zeb2 as cdh, transcription as tx
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_cdh1 import OccupiedCadherin
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.contributions import translation as tr
from runs.contributions.l01_ajuba import factor as snai1
from runs.contributions.l04_mnt import MNTTemplate
from runs.expression_inventory import cytosol


class WT1Contact(PromoterBinding):
    source = "R-HSA-9767700. Assume 1/(U T) association and 2 T residence as for ZEB2."


class WT1Template(OccupiedCadherin):
    source = "PMID 10753894. Borrow ARID1A twofold basal weight as an uncalibrated positive sign."


free = cell.stock(nucleus, "promoter_competent_wt1", U)
bound = cell.stock(nucleus, "cdh1_wt1", U)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
output = WT1Template(bound=bound, opened=ac.opened, closed=ac.closed, productive=ac.productive,
                     actb=tx.actb_available, aldh2=tx.aldh2_available, rna=cdh.rna)
parts: tuple[Component, ...] = (
    output,
    WT1Contact(free=free, vacant=cdh.vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    RemodelerAccess(pool=free).named("wt1_promoter_access"),
    pt.synthesis(free, 0 * U / T, source="Conditional promoter-competent WT1 pulse."),
    pt.degradation(free, 0.05 / T, source="Borrow free ARID1A 20 T lifetime and bound protection."),
)


class EpicardialContext(Component):
    source = (
        "R-HSA-9767706, PMC2799392 Fig 4. Borrow mouse epicardial "
        "minus-KTS WT1 response. At epicardial=1 silence the occupied "
        "CDH1 footprint and enable SNAI1 recruitment. Intermediate "
        "values interpolate contexts without predicting isoform levels."
    )
    cdh_output: Flow = reads_flow(U / T)
    epicardial = parameter(0, within=(0, 1))
    switch = control(target=cdh_output, replace=(1 - epicardial) * cdh_output.baseline)


class Snai1Output(MNTTemplate):
    source = "PMC2799392. Assume 0.001 U maximal background Pol II weight and rapid export."


# Gate binding through the amount of accessible promoter. The same WT1
# factor cannot occupy both loci. New SNAI1 feeds AJUBA and PRC2 capture.
context = EpicardialContext(cdh_output=output.produce)


class Snai1Dock(PromoterBinding):
    source = "Borrow CDH1 exchange scales in the competent epicardial fraction."
    bind = cycle(
        rate=context.epicardial * PromoterBinding.association * PromoterBinding.free
             * ac.recruitable.of(PromoterBinding.vacant, PromoterBinding.opened, PromoterBinding.closed),
        per_cycle=[spend(1, PromoterBinding.free), spend(1, PromoterBinding.vacant),
                   form(1, PromoterBinding.bound)],
    )


site = cell.stock(nucleus, "snai1_promoter", U)
occupied = cell.stock(nucleus, "snai1_promoter_wt1", U)
message = cell.stock(cytosol, "snai1_mrna", U)
inactive = cell.stock(cytosol, "inactive_snai1_mrna", U)
engaged = cell.stock(cytosol, "snai1_ribosomes", U)
start.update({site: 0.001 * U, occupied: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U})
parts += (
    context,
    Snai1Dock(free=free, vacant=site, bound=occupied, opened=ac.opened, closed=ac.closed),
    Snai1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("snai1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=snai1).named("translate_snai1"),
)

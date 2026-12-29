"""One GMNC-E2F4 assembly can initiate the FOXJ1 to DNAI1 branch.

R-HSA-9960945. Borrow GMNC dependence of FOXJ1 from mouse airway
(PMC4772991) and the direction of DNAI1 promoter activity from
human airway basal cells (Didon et al., PMC3710277). Assume an
effective FOXJ1-dependent site with permissive cofactors. Direct
physical binding at DNAI1 is unresolved.

GMNC-E2F4-DP1 can occupy FOXJ1 or MCIDAS. Each bound promoter
holds one assembly. Translation of FOXJ1 and then DNAI1 competes
with DEUP1 for ribosomes. Supply DNAI2 and the DNAAF5 focus to
observe downstream pairing for both distal and proximal dynein.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_gmnc import assembled
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l12_dnai1 import one
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class AirwayDock(PromoterBinding):
    source = "Borrow MCIDAS open-dependent recruitment and 2 T residence."


class AirwayOutput(MNTTemplate):
    source = "Use 0.001 U background weight per promoter. Assume rapid export and product arrival."


foxj1 = cell.stock(nucleus, "free_foxj1", U)
start: dict[Stock, Quantity] = {foxj1: 0 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=foxj1).named("foxj1_access"),
    degradation(foxj1, 0.1 / T, source="Borrow 10 T lifetime from free FOXA2."),
)
for gene, factor, product in (("foxj1", assembled, foxj1), ("dnai1", foxj1, one)):
    site = cell.stock(nucleus, gene + "_promoter", U)
    bound = cell.stock(nucleus, gene + "_promoter_engaged", U)
    message = cell.stock(cytosol, gene + "_mrna", U)
    inactive = cell.stock(cytosol, gene + "_inactive_mrna", U)
    engaged = cell.stock(cytosol, gene + "_ribosomes", U)
    start.update({site: 0.001 * U, bound: 0 * U, message: 0 * U, inactive: 0 * U, engaged: 0 * U})
    parts += (
        AirwayDock(free=factor, vacant=site, bound=bound, opened=ac.opened,
                   closed=ac.closed).named(gene + "_dock"),
        AirwayOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=bound, message=message).named(gene + "_output"),
        tr.MessageDecay(message=message, inactive=inactive).named(gene + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_" + gene),
    )

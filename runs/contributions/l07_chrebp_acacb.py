"""ACACB translation supplies outer-surface apo-ACC2, before HLCS.

R-HSA-9856548 supplies the ACACB target assignment. PMIDs 16885160
and 17148476 support hepatic carbohydrate control and tandem binding.
Transfer G6P sensitivity from FASN as a proxy. Do not assume a measured
ACC2 coefficient from ACC1 data. Each translated chain adds one apo
site with rapid mitochondrial surface localization, leaving biotin
activation and attachment to cytosol-facing HLCS. Keep optional direct
active ACC2 delivery off for this comparison.

At matched 0.001 U ACACA and ACACB elements vary ChREBP with fixed
MLX and biotin. Follow ACC1 versus ACC2 loading, local malonyl-CoA
and CPT1 occupancy. Each bound element reserves two matched dimers.
Include apo, active and carboxylated sites and retirement in the ACC2
balance. Only mature sites carry biotin. No supply to bulk malonyl-CoA
until local dispersion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mlxipl import factor
from runs.contributions.l06_hlcs_acc2 import apo
from runs.contributions.l07_chrebp_acaca import AccOutput
from runs.contributions.l07_chrebp_fasn import FasnChore, g6p
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


site = cell.stock(nucleus, "acacb_chore", U)
bound = cell.stock(nucleus, "acacb_chrebp_mlx_tandem", U)
message, inactive, busy = (cell.stock(cytosol, "acacb_" + k, U) for k in ("message", "inactive", "ribosomes"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, bound, message, inactive, busy)}
parts: tuple[Component, ...] = (
    FasnChore(factor=factor, site=site, bound=bound, sugar=g6p).named("acacb_chore_contact"),
    AccOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=bound, message=message).named("acacb_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("acacb_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=apo).named("translate_acacb"),
    pt.degradation(apo, 0.05 / T, source="Borrow apo-ACC1 20 T lifetime. Active loss remains in l03_acacb."),
    RemodelerAccess(pool=apo).named("apo_acc2_access"),
)

"""Golgi cyclin B2 draws on the CDK1 cohort shared with cyclin B1.

O95067. PMC2198800 supports localized human cyclin B2-CDK1 and
Golgi disassembly with GM130 Ser25 phosphorylation in CHO cells.
Use a G2/M pulse, with permissive kinase activation. No direct G1/S
transition or cadherin mechanism assigned. Track a distinct accessible
GM130 tail subset outside existing occupied interphase assemblies.

At matched free CDK1 and B1 vary Golgi-localized cyclin B2. Compare
B1-dependent IRP2 marking and ferritin assembly. Each B2 complex
retains one CDK1. Each modified tail carries one ATP phosphate until
later reset. Do not infer organelle morphology from mark counts.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_fscn1 import FascinMark
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ireb2 import cdk, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GolgiCyclin(TransContact):
    source = "Assume 1/(U T) pairing and 2 T residence over a short mitotic pulse."


class GolgiTailMark(FascinMark):
    source = "Use 1/(U² T) low-load transfer to exposed tails at the B1 reference scale."


cyclin, active, bare, marked = (cell.stock(cytosol, label, U) for label in (
    "golgi_ccnb2", "golgi_ccnb2_cdk1", "golgi_accessible_gm130_s25", "golgi_gm130_ps25",
))
parts: tuple[Component, ...] = (
    Access(pool=cyclin).named("ccnb2_access"),
    synthesis(cyclin, 0 * U / T, source="Optional localized B2 supply."),
    degradation(cyclin, 0.05 / T, source="Assume 20 T unpaired lifetime before mitotic exit."),
    GolgiCyclin(receptor=cyclin, sites=cdk, occupied=active),
    GolgiTailMark(kinase=active, free=bare, marked=marked, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cyclin, active, bare, marked)}

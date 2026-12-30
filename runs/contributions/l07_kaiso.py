"""Partition free p120 between surface cadherin and nuclear Kaiso.

R-HSA-9767779 and R-HSA-9767787 support conditional CDH1 repression
by ZBTB33. Assume a compatible promoter context. No mapping from the
bulk CpG ledger to this specific locus. PMID 15817151 supports
p120 inhibition of Kaiso binding at a different promoter. Transfer
that direction as a hypothesis, with rapid shuttling of free p120.

One p120 bound to Kaiso cannot stabilize surface E-cadherin. Conversely,
retention at the junction can leave more Kaiso for the shared CDH1
footprint, reducing basal RNA before export. Count the nuclear complex
in the CTNND1 balance alongside free, junctional and released forms.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs import expression_sources
from runs.contributions.l01_p120 import p120
from runs.contributions.l04_zeb2 import PairedFootprint, vacant
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class KaisoBinding(PairedFootprint):
    source = "Q86T24. Assume ZEB2 promoter kinetics and complete repression while held."


class KaisoMask(BAF45Binding):
    source = "PMID 15817151. Assume 1/(U T) capture including import and 2 T nuclear residence."


factor = cell.stock(nucleus, "free_zbtb33", U)
held = cell.stock(nucleus, "ctnnd1_zbtb33", U)
bound = cell.stock(nucleus, "cdh1_zbtb33", U)
parts: tuple[Component, ...] = (
    KaisoBinding(free=factor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    KaisoMask(scaffold=factor, partner=p120, assembled=held),
    RemodelerAccess(pool=p120).named("ctnnd1_access"),
    RemodelerAccess(pool=factor).named("kaiso_access"),
    synthesis(factor, 0 * U / T, source="Optional CDH1-competent nuclear Kaiso pulse."),
    degradation(factor, 0.1 / T, source="Borrow ZEB1 free 10 T lifetime."),
)
start: dict[Stock, Quantity] = {factor: 0 * U, held: 0 * U, bound: 0 * U}


# ZBTB33 (UniProt Q86T24, GO:0008327) supplies the nucleus pool read by KaisoBinding.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ZBTB33", factor, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

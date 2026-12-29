"""PMID 31722219, CCDC84 K31 acetylation enhances human SAS-6
recognition by CDH1. Consider mitotic exit only, with nuclear envelope
open and NAT10 and acetyl donor accessible to CENATAC. No persistent
cytoplasmic copy of nuclear NAT10. Limit the closed pulse to the
acetylation phase, before subsequent SIRT1 resetting.

At matched APC-FZR1 compare residual SASS6 and competing cyclin B
tagging. Count SASS6 across all five stages, proteasome and products,
and count Ub by stage as in RNF157. The linkage and four-transfer
commitment are borrowed approximations. No inference of centriole count.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l10_nat10 import active, acetyl_coa, coa
from runs.contributions.l09_rnf157 import exit_route, late
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SasRecognition(Component):
    source = (
        "Assume acetyl transfer at 0.5/T with unit partners, like the "
        "single NAT10 RNA substrate scale. No RNA remodeling ATP charge. "
        "Approximate affinity enhancement by doubling initiation at 1 U "
        "modified CENATAC, saturating at threefold. No change in extension."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    apc: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    modify = parameter(0.5 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    activate = cycle(rate=modify * enzyme * donor * free,
                     per_cycle=[move(1, donor, released), move(1, free, acetyl)])
    initiate = cycle(
        rate=transfer * apc * substrate * charged * (1 + 2 * acetyl / (half + acetyl)),
        per_cycle=[move(1, substrate, first), move(1, charged, idle)], publish_extent=True,
    )


free, acetyl, busy, products = (
    cell.stock(cytosol, name, U) for name in
    ("mitotic_cenatac", "acetyl_cenatac", "proteasome_sass6", "sass6_peptide_equivalents")
)
chain = tuple(cell.stock(cytosol, f"sass6_ub_{i}", U) for i in range(5))
parts: tuple[Component, ...] = (
    SasRecognition(enzyme=active, donor=acetyl_coa, released=coa, free=free, acetyl=acetyl,
                   apc=late.active, substrate=chain[0], first=chain[1],
                   charged=late.charged_c, idle=late.ube2c),
    *exit_route("sass6", chain, busy, products)[1:],
    # Untagged SASS6 is also drawn by primed STIL in l05_stil. One policy, owned here.
    Access(pool=chain[0]).named("l05_untagged_sass6_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, acetyl, busy, products, *chain)}

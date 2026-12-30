"""MAR01437, Q01581 RHEA:10189 and P04035 RHEA:15989.

AACS and ACAT2 supply C4 acetoacetyl-CoA. Add C2 acetyl-CoA to
produce the existing (S)-HMG-CoA consumed by HMGCLL1. Reduction at
the cytosolic ER face instead supplies (R)-mevalonate to MVK. Each
completed passage frees both CoA molecules and spends two NADPH,
keeping all six carbons. Buffer water and protons. No matrix exchange.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l03_hmgcll1 import hmg
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l07_aacs import acetoacetyl_coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mvk import mevalonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MevalonateSupply(Component):
    source = (
        "Human UniProt Q01581 and P04035, biosynthetic direction. Assume "
        "independent 1 U substrate midpoints and 1/T maximal turnover "
        "as for MVK. Pool two sequential hydride transfers under one "
        "limiting NADPH response, charging both on completion."
    )
    synthase: Stock = reads_amount(U)
    reductase: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    condensation = parameter(1 / T, nonnegative=True)
    reduction = parameter(1 / T, nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # HMGCS1 Q01581, human apparent Km 29 uM for acetyl-CoA, PMID 7913309.
    # Assume 100 micromolar per U for acetyl_coa. Replace the assumed midpoint and retain the limiting rate.
    apparent_hmgcs1_acetyl = parameter(0.29 * U, within=(1e-8, 100000))
    condense = cycle(rate=condensation * synthase * acetyl / (apparent_hmgcs1_acetyl + acetyl) * keto / (1 * U + keto),
                     per_cycle=[move(1, acetyl, free), move(1, keto, intermediate)],
                     publish_extent=True)
    reduce = cycle(rate=reduction * reductase * intermediate / (1 * U + intermediate)
                   * reduced / (1 * U + reduced),
                   per_cycle=[spend(1, intermediate), form(1, free), form(1, product),
                              move(2, reduced, oxidized)], publish_extent=True)


hmgcs1 = cell.stock(cytosol, "active_hmgcs1", U)
hmgcr = cell.stock(cytosol, "er_active_hmgcr", U)
route = MevalonateSupply(synthase=hmgcs1, reductase=hmgcr, acetyl=donor, keto=acetoacetyl_coa,
                         intermediate=hmg, free=coa, reduced=nadph, oxidized=nadp, product=mevalonate)
parts: tuple[Component, ...] = (
    route,
    Access(pool=acetoacetyl_coa).named("cytosolic_acetoacetyl_coa_access"),
    Access(pool=hmg).named("cytosolic_hmg_coa_access"),
    *(p for e in (hmgcs1, hmgcr) for p in (
        synthesis(e, 0.05 * U / T, source="Assume balanced delivery at unit active abundance."),
        degradation(e, 0.05 / T, source="Borrow HMGCLL1 lifetime at fixed sterol status."),
    )),
)
start: dict[Stock, Quantity] = {hmgcs1: 1 * U, hmgcr: 1 * U}

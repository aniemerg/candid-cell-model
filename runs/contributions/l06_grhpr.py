"""Compare LDH4 lactate production at equal hydroxypyruvate with varying NADPH.

Conserve hydroxypyruvate + glycerate within this pulse and each redox
pair separately across all consumers, allowing external NADH repair.
Only this reduction direction is considered at low initial glycerate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l05_txnrd1 as tx, l06_ldh4 as ld
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxypyruvateReduction(Component):
    source = (
        "Q9UBQ7 GO:0008465 and GO:0016618. PMID 16198644, recombinant "
        "human GRHPR in glyoxylate studies, apparent cofactor Km 2.42 mM "
        "NADH versus 0.011 mM NADPH. Borrow for hydroxypyruvate at an "
        "assumed local 1 mM per U. One common site budget with competing "
        "cofactor saturation, equal turnover and low substrate occupancy. "
        "Buffer H+. Activity set to give 1/T at 1 U active sites with "
        "saturating cofactor. Reuse l10_phgdh NADH and l05_spr NADPH allocation."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    h: Stock = reads_amount(U)
    p: Stock = reads_amount(U)
    oxidized_h: Stock = reads_amount(U)
    oxidized_p: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    # Express both occupancy terms in NADH-equivalent U.
    preference = parameter(2.42 / 0.011, nonnegative=True)
    use_h = cycle(
        rate=activity * sites * substrate * h / (2.42 * U + h + preference * p),
        per_cycle=[move(1, substrate, product), move(1, h, oxidized_h)], publish_extent=True,
    )
    use_p = cycle(
        rate=activity * sites * substrate * preference * p / (2.42 * U + h + preference * p),
        per_cycle=[move(1, substrate, product), move(1, p, oxidized_p)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_grhpr_sites", U)
substrate = cell.stock(cytosol, "hydroxypyruvate", U)
product = cell.stock(cytosol, "d_glycerate", U)
reaction = HydroxypyruvateReduction(
    sites=active, substrate=substrate, product=product, h=ld.nadh, p=tx.nadph,
    oxidized_h=ld.nad, oxidized_p=tx.nadp,
)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Illustrative effective expression and dimerization."),
    degradation(active, 0.05 / T, source="Assume the slow replacement timescale of LDH4."),
)
# Supply substrate explicitly. No competing glyoxylate in the tracked cohort.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_grhpr = measured_lifetime("GRHPR", active)
parts = life_grhpr.renew(parts)
start.update(life_grhpr.start)

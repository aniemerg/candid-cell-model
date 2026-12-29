"""Q8WXX5 PMID 33857403 Fig 1E. DNAJC9 recognizes somatic H3.3
and recruits HSP70 family folding activity. Select HSPA8 and one
cytosolic H3.3 pulse competing for newly synthesized H4C1 before
replication-coupled deposition. Leave MCM2 recruitment unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l07_daxx import variant
from runs.contributions.l07_naa40 import modified, protein
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class HistonePairFolding(Component):
    source = (
        "Borrow NAA40 unit pairing and equal access for both H4 forms. "
        "Assume one DNAJC9 per labile pair and one HSPA8 ATP cycle per "
        "successful release, with rapid nuclear import. Ignore retries "
        "and subsequent H4 N-terminal identity in the H3.3 pool."
    )
    helper: Stock = reads_amount(U)
    h3: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    helper_access = share(helper, capacity=limit * helper, grant=proportional)
    h3_access = share(h3, capacity=limit * h3, grant=proportional)
    pairing = parameter(1 / (U * U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=pairing * helper * h3 * fresh,
                 per_cycle=[move(1, helper, pair), spend(1, h3), spend(1, fresh)])
    bind_ac = cycle(rate=pairing * helper * h3 * acetyl,
                    per_cycle=[move(1, helper, pair), spend(1, h3), spend(1, acetyl)])
    load = cycle(rate=recruit * pair * enzyme, per_cycle=[move(1, pair, held), spend(1, enzyme)])
    release = cycle(rate=turnover * held * atp,
                    per_cycle=[move(1, held, ready), form(1, helper), form(1, enzyme),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


helper, h3, pair, held = (
    cell.stock(cytosol, label, U) for label in (
        "available_dnajc9", "nascent_h33", "dnajc9_h33_h4", "dnajc9_h33_h4_hspa8",
    )
)
parts: tuple[Component, ...] = (
    HistonePairFolding(helper=helper, h3=h3, fresh=protein, acetyl=modified, pair=pair,
                       enzyme=hspa8, held=held, ready=variant, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(helper, 0.05 * U / T, source="Assume balanced DNAJC9 delivery at unit abundance."),
    degradation(helper, 0.05 / T, source="Borrow NAA40 free lifetime."),
)
# At matched H4 translation vary H3.3. Compare K20 delivery and HIRA
# recruitment. Each pair and held unit counts one H4, one H3.3 and one helper.
start: dict[Stock, Quantity] = {helper: 1 * U, h3: 0 * U, pair: 0 * U, held: 0 * U}

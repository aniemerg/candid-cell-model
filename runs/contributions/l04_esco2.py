"""R-HSA-2473152 selects ESCO1 or ESCO2. Represent ESCO2 on a
supplied centromeric SMC1A:SMC3:RAD21:STAG2 cohort during replication.
PMC7719617 reviews human K105 and K106. Pool the two singly modified
forms without imposing site order. PMID 22614755 links mouse Esco2
to Sororin recruitment. Assume a permissive PDS5 context and allow
stable retention in the doubly modified fraction only.

Compare equal preloaded rings and sororin with varying active ESCO2
for sororin occupancy and SAGA K9 acetylation. Count one ring in
every state and one sororin per retained ring. Relative to a bare
input, single plus twice double and retained gives this route's
acetyl-CoA cost and CoA return. End before mitosis, with no
additional loading into l01_stag2 or the STAG3 variant.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_saga import acetyl_coa, coa
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CentromereAcetylation(Component):
    source = (
        "Borrow basal SAGA 0.3/(U² T) per available lysine. Assume "
        "equal distributive transfers, 1 T sororin capture at unit "
        "partners and stable retention during this pulse. Protons buffered."
    )
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    sororin: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    transfer = parameter(0.3 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=2 * transfer * writer * donor * bare,
                  per_cycle=[move(1, donor, spent), move(1, bare, single)])
    second = cycle(rate=transfer * writer * donor * single,
                   per_cycle=[move(1, donor, spent), move(1, single, double)])
    hold = cycle(rate=binding * double * sororin,
                 per_cycle=[move(1, double, retained), spend(1, sororin)], publish_extent=True)


active, bare, single, double, sororin, held = states = tuple(cell.stock(nucleus, k, U) for k in (
    "replication_active_esco2", "centromeric_smc3", "centromeric_smc3_one_ac",
    "centromeric_smc3_two_ac", "available_sororin", "centromeric_smc3_two_ac_sororin",
))
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional S-phase ESCO2 supply."),
    degradation(active, 0.1 / T, source="Illustrative 10 T active lifetime."),
    CentromereAcetylation(writer=active, donor=acetyl_coa, spent=coa, bare=bare, single=single,
                          double=double, sororin=sororin, retained=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

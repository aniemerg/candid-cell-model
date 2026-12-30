"""Assemble replacement Pol I using a finite POLR1B pool.

Q9H9Y6 IDA 691516/17 and human cryo-EM doi:10.1038/s41594-021-00693-4
motivate one RPA2 per active enzyme. Count POLR1B already present in
the initial l07_sl1 cohort as assembled. Incoming POLR1B can complete
a separate stock of complementary sets including POLR1A. The two-input
law lumps assembly order and does not imply late insertion in vivo.

For a limiting comparison move 0.5 U from pol1_free to partial.
Supply 0.5 U POLR1B with and without further synthesis. Compare SL1
recruitment and 47S delivery to the same processome. The new assembly
extent increments the existing Pol I inventory, while WDR75-dependent
retirement and the existing POLR1A disposal routes retain their roles.
No second transcription flux or loss of assembled proteins is added.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs import expression_sources
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sl1 import pol1_free
from runs.nuclear_inventory import cell, nucleus


class PolICompletion(Component):
    source = (
        "Q9H9Y6. At 0.5 U free RPA2 assume 1 T assembly time, "
        "comparable to promoter clearance. Closed partner cohort."
    )
    subunit: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    join = cycle(
        rate=association * subunit * partial,
        per_cycle=[spend(1, subunit), spend(1, partial), form(1, complete)],
        publish_extent=True,
    )


polr1b = cell.stock(nucleus, "unassembled_polr1b", U)
partial = cell.stock(nucleus, "pol_i_partner_sets_without_rpa2", U)
start: dict[Stock, Quantity] = {polr1b: 0.5 * U, partial: 0 * U}
assembly = PolICompletion(subunit=polr1b, partial=partial, complete=pol1_free)
supply = pt.synthesis(polr1b, 0.05 * U / T, source="Assume balanced supply at 0.5 U free.")
loss = pt.degradation(polr1b, 0.1 / T, source="Assume free lifetime 10 T, longer than assembly.")
parts: tuple[Component, ...] = (
    assembly, supply, loss, RemodelerAccess(pool=polr1b).named("polr1b_access"),
)


# POLR1B (UniProt Q9H9Y6, RHEA:21248) supplies the nucleus pool read by PolICompletion.
# Combine folding and nuclear delivery into one effective transit. Deliver one subunit per
# chain and leave partner requirements to the existing reaction.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_polr1b = measured_lifetime("POLR1B", polr1b)
parts = life_polr1b.renew(parts)
start.update(life_polr1b.start)
expression_birth = expression_sources.replace_supply(
    parts, "POLR1B", life_polr1b.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

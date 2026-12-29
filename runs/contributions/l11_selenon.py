"""At equal finite oxidized SERCA2b and reduced SELENON input
compare binding alone (zero reduction) with productive reduction.
Only released active pumps enter existing calcium and ATP accounting.
Count one of each partner per contact. Transfer one effective reducing
equivalent from SELENON to pump. Stop before SELENON regeneration,
whose physiological electron source is unresolved in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tmem64 import stored, pump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ReductiveRecovery(Component):
    source = (
        "Q9NZV5 PMID 32817544 lower lumen calcium enhances redox "
        "association. PMID 25452428 reports SERCA2 activity recovery "
        "through lumen-facing cysteine reduction. Select a reversible "
        "oxidized SERCA2b cohort with negligible residual transport. "
        "One effective redox pair, no assignment of individual adducts. "
        "Approximate depletion response with 1 U midpoint on the ER "
        "pulse, no bulk calcium binding. Borrow TMEM64 1 T unit "
        "association and residence, assume similar transfer time."
    )
    reduced: Stock = reads_amount(U)
    impaired: Stock = reads_amount(U)
    contact: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    reduction = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=binding * reduced * impaired * (1 * U) / (1 * U + calcium),
                    per_cycle=[move(1, reduced, contact), spend(1, impaired)])
    leave = cycle(rate=release * contact, per_cycle=[move(1, contact, reduced), form(1, impaired)])
    restore = cycle(rate=reduction * contact,
                    per_cycle=[move(1, contact, oxidized), form(1, available)], publish_extent=True)


reduced, oxidized, impaired, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_reduced_selenon", "er_oxidized_selenon", "er_oxidized_serca2b", "er_selenon_serca2b",
    )
)
parts: tuple[Component, ...] = (
    ReductiveRecovery(reduced=reduced, impaired=impaired, contact=held, oxidized=oxidized,
                      available=pump, calcium=stored),
    Access(pool=held).named("selenon_serca_contact_access"),
    Access(pool=reduced).named("reduced_selenon_access"),
    synthesis(reduced, 0 * U / T, source="Optional reduced ER supply only."),
    *(degradation(s, 0.02 / T, source="Assume free lifetime as for SERCA2b.") for s in (reduced, oxidized)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

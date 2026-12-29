"""R-HSA-9986518. PMIDs 32439656 and 32459176 support mutually
exclusive EMC8 and EMC9. PMID 33964204 human WNK1 shields EMC2
at its EMC8 interface. Model release upon EMC8 capture and extrapolate
that handoff to EMC9. No kinase reaction. Resolve one EMC2 plus one
alternative subunit per seven-chain ER membrane allotment. The latter
represents availability, without asserting a stable isolated intermediate.

Substitute subunits for initial l02_emc.available. Compare VAMP-like
tail-anchor demand and SRP-dependent cargo transfer at matched ER sets.
The existing assembled synthesis and loss own background replacement.
Track new complexes by branch extent until mixing at equal activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_emc import available
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class Shield(Component):
    source = "Assume 1 T capture at unit inputs and 2 T residence. Protect bound EMC2."
    free: Stock = reads_amount(U)
    wnk: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * free * wnk, per_cycle=[move(1, free, held), spend(1, wnk)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, free), form(1, wnk)])


class EmcHandoff(Component):
    source = (
        "Assume unit encounters for both direct and WNK1-assisted pairing "
        "and ER assembly. Free partners stable on this short pulse."
    )
    free: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    wnk: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    direct = cycle(rate=binding * free * partner, per_cycle=[move(1, free, paired), spend(1, partner)])
    handoff = cycle(rate=binding * held * partner,
                    per_cycle=[move(1, held, paired), spend(1, partner), form(1, wnk)])
    finish = cycle(rate=binding * paired * membrane,
                   per_cycle=[move(1, membrane, active), spend(1, paired)], publish_extent=True)


free, wnk, held, membrane, eight, nine, pair8, pair9 = (
    cell.stock(cytosol, key, U) for key in (
        "free_emc2", "available_wnk1", "wnk1_emc2", "er_emc_membrane_sets",
        "free_emc8", "free_emc9", "emc2_emc8", "emc2_emc9",
    )
)
parts: tuple[Component, ...] = (
    Shield(free=free, wnk=wnk, held=held),
    degradation(free, 0.2 / T, source="Assume twice idle complex loss for exposed EMC2."),
    *(Access(pool=s).named(s.key.replace(".", "_") + "_emc_access")
      for s in (free, held, membrane, eight, nine)),
    *(EmcHandoff(free=free, held=held, wnk=wnk, partner=subunit, paired=pair,
                 membrane=membrane, active=available).named(name)
      for subunit, pair, name in ((eight, pair8, "emc8_entry"), (nine, pair9, "emc9_entry"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, wnk, held, membrane, eight, nine, pair8, pair9)}

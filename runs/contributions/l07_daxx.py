"""Route a defined H3.3-H4 pool through DAXX or HIRA.

Q9UER7 IDA 739450/1, PMID 23142979 (human DAXX:H3.3-H4 structure)
and PMID 21047901 (distinct predeposition complexes) motivate two
capture routes. The general H3K9 pool lacks variant identity. Move 1 U
from l07_saga.k9_free to variant for a scenario with an explicitly
designated H3.3 cohort. Keep all other histone positions implicit.

Assume a single available nuclear dimer pool feeds both chaperones.
Compare with and without HIRA via DAXX commitments and shared SPOP
tagging. Bound DAXX is provisionally protected. Include held DAXX in
the existing client balance. Both depositions restore one unmodified
K9 site, losing locus information. Count delivery in dimer equivalents,
without specifying nucleosome stoichiometry or ATP consumption by
downstream remodelers. No intrinsic DAXX ATPase is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_saga import k9_free
from runs.contributions.l09_spop import client as daxx
from runs.nuclear_inventory import cell, nucleus


class VariantHandoff(Component):
    source = (
        "PMID 21047901. Match both routes at 1 T capture with unit input "
        "and 1 T mean handoff, comparable to the SPOP tagging timescale. "
        "Assume closed preassembled HIRA sets and buffered acceptor capacity."
    )
    factor: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    deposited: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * factor * dimer,
        per_cycle=[spend(1, factor), spend(1, dimer), form(1, held)],
    )
    deposit = cycle(
        rate=delivery * held,
        per_cycle=[spend(1, held), form(1, factor), form(1, deposited)],
        publish_extent=True,
    )


variant = cell.stock(nucleus, "soluble_h33_h4", U)
hira = cell.stock(nucleus, "available_hira_sets", U)
daxx_bound = cell.stock(nucleus, "daxx_h33_h4", U)
hira_bound = cell.stock(nucleus, "hira_h33_h4", U)
start: dict[Stock, Quantity] = {
    variant: 0 * U, hira: 1 * U, daxx_bound: 0 * U, hira_bound: 0 * U,
}
first = VariantHandoff(factor=daxx, dimer=variant, held=daxx_bound, deposited=k9_free).named("daxx_handoff")
second = VariantHandoff(factor=hira, dimer=variant, held=hira_bound, deposited=k9_free).named("hira_handoff")
parts: tuple[Component, ...] = (
    first, second, RemodelerAccess(pool=variant).named("h33_access"),
    RemodelerAccess(pool=daxx).named("free_daxx_access"),
)

"""Hold CCT-derived beta-tubulin until transfer to folding cofactors.

At fixed beta input compare early soluble dimer delivery to IFT74 with
and without TBCA under delayed alpha availability. Include held beta in
both the tubulin and bound-GTP balances. Free and occupied TBCA sum to
the initial closed cohort. No nucleotide exchange on the storage step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_tubulin_cct import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaStorage(Component):
    source = (
        "R-HSA-389956, PMID 8706133. A and D capture quasi-native beta. "
        "Represent TBCA as an optional 1:1 reservoir upstream of the "
        "existing lumped D/E/C dimerization route. Return to its available "
        "intermediate approximates handoff. Assume negligible loss of "
        "unbound chains over the pulse. Borrow 1 T capture at unit TBCA "
        "and 2 T dwell from CCT client handling, 2/T combined access."
    )
    available: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * available * carrier,
                 per_cycle=[spend(1, available), spend(1, carrier), form(1, held)])
    release = cycle(rate=departure * held,
                    per_cycle=[spend(1, held), form(1, available), form(1, carrier)], publish_extent=True)


tbca = cell.stock(cytosol, "free_tbca", U)
held = cell.stock(cytosol, "tbca_beta_tubulin_gtp", U)
route = BetaStorage(available=beta.intermediate, carrier=tbca, held=held)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {tbca: 0 * U, held: 0 * U}

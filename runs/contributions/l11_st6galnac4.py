"""Follow the first and second Neu5Ac additions to core 1.

At fixed ST3GAL1 input compare ST6GALNAC2 extent and CMP exchange
when adding ST6GALNAC4. Sum core 1 ends including both sialylated
forms. Count two incorporated sialic acids per disialyl T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_dystroglycan import cmp, golgi_stock
from runs.contributions.l06_st6galnac2 import di, donor, mono
from runs.protein_turnover import degradation, synthesis


class SialylTExtension(Component):
    source = (
        "Q9H4F1. PMID 10207017 mouse recombinant ST6GalNAc IV and "
        "NCBI Gene 27090 human specificity support GalNAc-bearing "
        "glycoprotein substrate. Select this branch separately from "
        "the GlcNAc derivative in RHEA:53896. Borrow ST6GALNAC2 "
        "unit-input rate of 1/T, buffer H+, and share sialyl T "
        "above two pool equivalents/T."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=ceiling * acceptor, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(rate=activity * enzyme * donor * acceptor,
                   per_cycle=[move(1, acceptor, product), move(1, donor, released)], publish_extent=True)


active = golgi_stock("active_st6galnac4")
parts: tuple[Component, ...] = (
    SialylTExtension(enzyme=active, acceptor=mono, product=di, donor=donor, released=cmp),
    synthesis(active, 0 * U / T, source="Optional mature Golgi enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow ST6GALNAC2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

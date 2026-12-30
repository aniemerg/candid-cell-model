"""A resolved GNL3L-bound fraction of the shared pre-60S cohort.

Q9NVN8 RNA binding HDA 716659 and nucleolar IDA 716690/716692.
Human nuclear maturation experiments (PMID 41755636) support GNL3L
association with pre-60S and a requirement for GTPase activity in
early processing. Resolve this delay for a fraction of eL31/uL15
particles. Pool GNL3L recycling and GTPBP4 engagement into one exit.
This order is bookkeeping, without assuming physical exchange or
excluding simultaneous occupancy. The other route keeps its implicit
early processing. Bound material counts toward both protein inventories
and one large-subunit RNA set until it enters l06_gtpbp4.bound.

Borrow the adjacent nuclear GTPase pool size, capture rate, free-factor
turnover and rapid exchange with cytosolic guanine nucleotides. Assume
1/T progression at 0.25 U available GTPBP4 and 1 U GTP. One GTP debit
per completed GNL3L step is synthetic, with phosphate implicit. GTPBP4
hydrolysis remains a separate event. Inputs come from joint assembly.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions import l06_gtpbp4 as late, l10_cyclase as donor
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Gnl3lProcessing(Component):
    source = "PMID 41755636. Share incoming particles with the existing direct route."
    active: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    successor: Stock = reads_amount(U)
    advanced: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    loading = parameter(4 / (U * T), nonnegative=True)
    progression = parameter(4 / (U * U * T), nonnegative=True)
    ceiling = parameter(5 / T, nonnegative=True)
    factors = share(active, capacity=ceiling * active, grant=proportional)
    particles = share(particle, capacity=ceiling * particle, grant=proportional)
    capture = cycle(
        rate=loading * active * particle,
        per_cycle=[spend(1, active), spend(1, particle), form(1, bound)], publish_extent=True,
    )
    process = cycle(
        rate=progression * bound * gtp * successor,
        per_cycle=[spend(1, bound), spend(1, gtp), spend(1, successor),
                   form(1, active), form(1, gdp), form(1, advanced)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "available_gnl3l", U)
bound = cell.stock(nucleus, "gnl3l_pre60s", U)
processing = Gnl3lProcessing(
    active=active, particle=late.particle, bound=bound, successor=late.active,
    advanced=late.bound, gtp=donor.gtp, gdp=donor.gdp,
)
parts: tuple[Component, ...] = (
    processing,
    synthesis(active, 0.025 * U / T, source="Assumed balanced import at initial free GNL3L."),
    degradation(active, 0.1 / T, source="Assumed 10 T lifetime for mobile GNL3L."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, bound: 0 * U}


# GNL3L (UniProt Q9NVN8) supplies the nucleus pool read by Gnl3lProcessing.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "GNL3L", active, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

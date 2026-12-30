"""Compare PUS7 occupancy and other SAM consumption with equal early RNA.
Count free, bound and delivered Gln RNA. Each methylation event consumes
one SAM. The downstream pool merges both histories without assigning a
charging penalty or automatic loss to unmarked molecules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_pus7 import folded
from runs.contributions.l07_kmt2a import sam, sah
from runs.nuclear_inventory import cell, nucleus
from runs import expression_sources
from runs.protein_turnover import degradation


class GuanosineNine(Component):
    source = (
        "Q8TBZ6 RHEA:43156. PMID 30247717 human beta-like cell Gln "
        "tRNA and PMC6800469 human methyltransferase specificity. "
        "Assume G9 exposure before U13 processing and permissive folding "
        "without modification. Borrow PUS7 unit encounter and transit "
        "times. Assume 1/T methylation at 4 U nuclear SAM, 2/T access."
    )
    enzyme: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.25 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * early * enzyme, per_cycle=[move(1, early, occupied), spend(1, enzyme)])
    methylate = cycle(rate=transfer * occupied * donor,
                      per_cycle=[move(1, occupied, mature), move(1, donor, spent), form(1, enzyme)],
                      publish_extent=True)
    bypass = flow(source=early, target=mature, rate=transit * early, publish_total=True)


active = cell.stock(nucleus, "active_trmt10a", U)
early = cell.stock(nucleus, "gln_trna_before_g9_processing", U)
bound = cell.stock(nucleus, "trmt10a_bound_gln_trna", U)
# TRMT10A (UniProt Q8TBZ6, RHEA:43156) supplies the nucleus pool read by GuanosineNine.
# Combine folding and nuclear delivery into one effective transit. Assume one available site
# per mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "TRMT10A", active, 0.1 * U / T,
    source='Assume balanced import at 1 U free enzyme.',
    route="nuclear", existing_message=True,
)
parts: tuple[Component, ...] = (
    GuanosineNine(enzyme=active, early=early, occupied=bound, donor=sam, spent=sah, mature=folded),
    *expression_birth.parts,
    degradation(active, 0.1 / T, source="Borrow PUS7 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, early: 0 * U, bound: 0 * U}
start.update(expression_birth.start)

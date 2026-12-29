"""SOX17 partitions TCF7L2 and beta-catenin away from TBL assembly.

Q9H6I2 PMID 17875931 reports ternary association and proteasome-
sensitive loss of both partners in cell studies. Transfer to a
permissive intestinal context only. Use unmodified TCF7L2. Assume
concerted assembly and paired commitment, then independent delivery.
The precise tagging mechanism is unresolved. Keep these committed
chains separate from KDM2A-tagged CTNNB1 until proteasome capture.

Vary SOX17 at equal nuclear partners. Follow TBL occupancy, free
proteasome slots and AXIN2 template production. Each ternary holds
one SOX17 and one of each client. Release SOX17 before delivery.
Count both clients separately through committed, busy and peptide
states, reusing the beta-catenin processing reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_kdm2a import client, occupied
from runs.contributions.l09_spop import nuclear_slots
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l10_pias4_sumo import tcf
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SoxCommitment(Component):
    source = (
        "Borrow TBL ternary 1/(U² T) association and 2 T dwell. "
        "Assume equal escape and commitment hazards, with recognition "
        "machinery implicit and no assigned E3 or GSK3 step."
    )
    sox: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    assembly: Stock = reads_amount(U)
    diverted: Stock = reads_amount(U)
    destined: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    loss = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=on * sox * beta * factor,
                    per_cycle=[spend(1, sox), spend(1, beta), spend(1, factor), form(1, assembly)])
    escape = cycle(rate=off * assembly,
                   per_cycle=[spend(1, assembly), form(1, sox), form(1, beta), form(1, factor)])
    commit = cycle(rate=loss * assembly,
                   per_cycle=[spend(1, assembly), form(1, sox), form(1, diverted), form(1, destined)],
                   publish_extent=True)


sox, held, beta, factor, busy, retired = states = tuple(cell.stock(nucleus, key, U) for key in (
    "sox17", "sox17_ctnnb1_tcf7l2", "sox17_committed_ctnnb1", "sox17_committed_tcf7l2",
    "proteasome_tcf7l2", "tcf7l2_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    SoxCommitment(sox=sox, beta=client, factor=tcf, assembly=held, diverted=beta, destined=factor),
    Access(pool=held).named("sox17_complex_access"),
    Access(pool=sox).named("sox17_access"),
    synthesis(sox, 0 * U / T, source="Conditional SOX17 nuclear delivery."),
    degradation(sox, 0.1 / T, source="Illustrative 10 T free regulatory protein lifetime."),
    Delivery(extracted=beta, available=nuclear_slots, occupied=occupied).named("deliver_sox17_ctnnb1"),
    Delivery(extracted=factor, available=nuclear_slots, occupied=busy).named("deliver_tcf7l2"),
    Process(bound=busy, free=nuclear_slots, products=retired).named("process_tcf7l2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

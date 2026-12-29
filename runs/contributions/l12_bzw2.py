"""PMID 21745818. Human BZW2 (5MP1) interacts with eIF2 and
inhibits translation. Transfer the proposed impaired ternary complex
recruitment from yeast to a human sensitivity case. Track the interval
before eIF5-dependent start recognition. No change in start codon
identity or cadherin binding inferred from this mechanism.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_exchange import ready
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TernaryRetention(Component):
    source = (
        "Assume buffered initiator tRNA, one 5MP1 per eIF2-GTP and "
        "no ribosome loading while occupied. Borrow l12_eif5 unit-input "
        "capture and 2 T basal residence. Return ready eIF2 without "
        "GTP hydrolysis. Stable factor pulse."
    )
    available: Stock = reads_amount(U)
    mimic: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * available * mimic,
                 per_cycle=[move(1, available, occupied), spend(1, mimic)], publish_extent=True)
    detach = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, available), form(1, mimic)])


free = cell.stock(cytosol, "available_bzw2", U)
held = cell.stock(cytosol, "bzw2_eif2_ternary_complex", U)
parts: tuple[Component, ...] = (TernaryRetention(available=ready, mimic=free, occupied=held),)
# At fixed eIF2 and CDH1 template vary BZW2 and follow scanning complexes.
# Include held in eIF2, bound GTP and BZW2 totals but never in ribosomes.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

"""At fixed NAD pulse compare NNMT consumption and KPNB1 marking.

Each automodification leaves one ADP-ribose on the protein and one
free nicotinamide. Track PARP6 in both forms, accounting for removal
of ADP-ribose with retired modified protein. No dendrite phenotype.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AutoModification(Component):
    source = (
        "Q2NL67 RHEA:54424 PMID 25043379 and PMC4698753 PARP6 "
        "auto-MARylation. Assume a cytosolic cohort with one accessible "
        "acidic site per enzyme. Use an effective cis reaction without "
        "assigning the specific residue. Ignore further sites, external "
        "targets and reversal during the pulse. Borrow PARP16 donor half "
        "scale 1 U and 0.5/T self-transfer. Share unmodified protein "
        "between marking and loss above two pools/T."
    )
    active: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(active, capacity=ceiling * active, grant=proportional)
    transfer = cycle(rate=activity * active * donor / (donor + 1 * U),
                     per_cycle=[move(1, active, modified), move(1, donor, released)], publish_extent=True)


active = cell.stock(cytosol, "parp6_unmarked", U)
modified = cell.stock(cytosol, "parp6_mono_adp_ribosylated", U)
parts: tuple[Component, ...] = (
    AutoModification(active=active, modified=modified, donor=nad, released=nicotinamide).named("parp6_automodification"),
    synthesis(active, 0 * U / T, source="Optional unmodified enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow PARP16 20 T lifetime."),
    degradation(modified, 0.05 / T, source="Assume equal retirement including bound ADP-ribose."),
)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U}

"""Q9UL63. PMID 31285494 identifies human CTLH-dependent muskelin
turnover. Use the GID4-accessible CTLH pool and its existing UBE2H
assignment (PMID 29911972) for a conditional self-targeting cohort.
UBE2H use here is a transfer assumption, not exclusive specificity.
Compare other GID clients. Include intermediates in both ligase
and muskelin totals and count one ubiquitin per spent UBE2H charge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_gid import ligase, charged, idle
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuskelinOccupancy(InhibitorBinding):
    source = (
        "One muskelin per available CTLH recruitment unit. Assume "
        "1 T unit association and 2 T residence before first transfer. "
        "Protect the remainder of the ligase through commitment."
    )


class MuskelinRelease(Component):
    source = (
        "Keep CTLH occupied until the fourth transfer. Assume rapid "
        "separation and reuse upon reaching the l09_gid threshold. "
        "Use the same 1 T per transfer at unit charged UBE2H."
    )
    current: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    finish = cycle(rate=transfer * current * loaded,
                   per_cycle=[move(1, current, tagged), form(1, enzyme), move(1, loaded, idle)],
                   publish_extent=True)


class HeldTransfer(Component):
    source = MuskelinRelease.source
    current: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    add = cycle(rate=transfer * current * loaded,
                per_cycle=[move(1, current, following), move(1, loaded, idle)])


client = cell.stock(cytosol, "available_muskelin", U)
stages = tuple(cell.stock(cytosol, f"ctlh_muskelin_ub_{i}", U) for i in range(4))
tagged = cell.stock(cytosol, "muskelin_ub4", U)
busy = cell.stock(cytosol, "proteasome_muskelin", U)
products = cell.stock(cytosol, "muskelin_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    MuskelinOccupancy(inhibitor=client, partner=ligase, bound=stages[0]),
    Access(pool=ligase).named("ctlh_muskelin_access"),
    Access(pool=stages[0]).named("muskelin_first_access"),
    *(HeldTransfer(current=stages[i], following=stages[i+1], loaded=charged,
                   idle=idle).named(f"muskelin_transfer_{i+1}") for i in range(3)),
    MuskelinRelease(current=stages[-1], tagged=tagged, enzyme=ligase, loaded=charged, idle=idle),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_muskelin"),
    Process(bound=busy, free=free, products=products).named("process_muskelin"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, *stages, tagged, busy, products)}

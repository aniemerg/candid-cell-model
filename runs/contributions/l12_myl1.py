"""P05976, PMIDs 30215711 and 8145163. Follow one head equivalent
of fast skeletal myosin with one essential MYL1 and one regulatory
MYLPF. Treat l01_mylk2 light and marked as sites on completed heads.
PMID 19458282, motility assays, cautions against a universal shift in
calcium dependence. Assume equal turnover before and after marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_mylk2 import light, marked, calcium
from runs.contributions.l01_myom1 import local_atp, local_adp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FastHead(Component):
    source = (
        "Assume an assembled heavy-chain backbone with MYLPF already "
        "bound and stable completion in 1 T at unit MYL1. Assume rapid "
        "access to M-band adenylates, one ATP per crossbridge cycle "
        "and available thin filament. Use a rapid calcium response "
        "with 1 U midpoint and 1/T at unit local ATP and saturating "
        "calcium. Ignore calcium depletion by the thin filament."
    )
    precursor: Stock = reads_amount(U)
    essential: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    cycling = parameter(1 / (U * T), nonnegative=True)
    relative = parameter(1, nonnegative=True)
    complete = cycle(rate=assembly * precursor * essential,
                     per_cycle=[move(1, precursor, ready), spend(1, essential)])
    _heads = ready + relative * primed
    work = cycle(rate=cycling * _heads * atp * signal / (1 * U + signal),
                 per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


precursor = cell.stock(cytosol, "fast_mylpf_head_without_myl1", U)
essential = cell.stock(cytosol, "available_fast_myl1", U)
parts: tuple[Component, ...] = (
    Access(pool=precursor).named("fast_head_access"),
    FastHead(precursor=precursor, essential=essential, ready=light, primed=marked,
             signal=calcium, atp=local_atp, adp=local_adp, pi=phosphate_c),
    synthesis(precursor, 0 * U / T, source="Optional fast skeletal assembly cohort."),
    degradation(precursor, 0.01 / T, source="Borrow slow unengaged myosin loss from MYO5C."),
)
# Replace preloaded MYLPF sites with precursor and compare local CKM
# recharge across MYL1 inputs. Both completed states hold one MYL1.
start: dict[Stock, Quantity] = {precursor: 0 * U, essential: 0 * U}

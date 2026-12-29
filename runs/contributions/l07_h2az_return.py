"""Recover canonical H2A after l10_srcap swaps a nucleosomal dimer.

Q6ZRS2 ATP hydrolysis and productive exchange already belong to
l10_srcap. Its annotation of 66 µM ATP (PMID 10347196) does not set
a rate for subsequent chaperone action. doi:10.1038/nature12922
supports H2A.Z removal and recognition by ANP32E. PMID 20002496
reports nucleosome formation and H2A-H2B association for human NAP1L1.
Assume independent refill from displaced dimers by a minor nuclear
NAP1L1 pool. No direct handoff or second ATP hydrolysis inferred.

Supply CFDP1 and compare ANP32E present versus absent. Count vacant
positions alongside canonical, ubiquitinated and deposited states.
Count variant across free, deposited and ANP32E-bound forms. Each
refill restores a canonical substrate to PRC1 and SRCAP. Protect
occupied ANP32E from turnover until the donor is released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l10_srcap as swap
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, h2a, nucleus
from runs.protein_turnover import synthesis, degradation


class DimerRecovery(Component):
    source = (
        "Assume one chaperone site per dimer, unit encounter hazard "
        "at 1 U partners, 2 T mean variant retention. Refill consumes "
        "one vacant position and one canonical dimer."
    )
    extractor: Stock = reads_amount(U)
    loader: Stock = reads_amount(U)
    variant: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    deposition = parameter(1 / (U * U * T), nonnegative=True)
    remove = cycle(rate=capture * extractor * variant,
                   per_cycle=[spend(1, extractor), move(1, variant, held), form(1, gap)])
    return_dimer = cycle(rate=release * held, per_cycle=[move(1, held, free), form(1, extractor)])
    refill = cycle(rate=deposition * loader * gap * donor,
                   per_cycle=[move(1, donor, restored), spend(1, gap)], publish_extent=True)


extractor = cell.stock(nucleus, "free_anp32e", U)
loader = cell.stock(nucleus, "active_nap1l1", U)
held = cell.stock(nucleus, "anp32e_h2az_h2b", U)
gap = cell.stock(nucleus, "vacated_h2az_position", U)
start: dict[Stock, Quantity] = {extractor: 0.5 * U, loader: 0.1 * U, held: 0 * U, gap: 0 * U}
parts: tuple[Component, ...] = (
    synthesis(extractor, 0.05 * U / T, source="Assume replacement of 0.5 U over 10 T."),
    synthesis(loader, 0.01 * U / T, source="Assume lower nuclear delivery of NAP1L1."),
    degradation(extractor, 0.1 / T, source="Assume 10 T free lifetime."),
    degradation(loader, 0.1 / T, source="Assume 10 T nuclear lifetime."),
    RemodelerAccess(pool=extractor).named("anp32e_access"),
    DimerRecovery(extractor=extractor, loader=loader, variant=swap.deposited, held=held,
                  free=swap.variant, gap=gap, donor=swap.displaced, restored=h2a),
)

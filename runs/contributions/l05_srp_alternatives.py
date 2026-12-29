"""P37108 and Q9UHB9, PMID 11089964. The 7SL RNA connects the
SRP9/14 and SRP68/72 modules. PMID 7730321 and PMC2119694 support
their respective RNA binding. Assume either module can load first
before SRP19. The model needs no direct SRP14 to SRP68 contact.

At matched unbound RNA and SRP9/14 compare SRP68 pulses for SRP19
uptake and ribosome targeting. Count one 7SL in each intermediate,
assembled particle and targeted complex. Supply unbound RNA instead
of the corresponding preloaded input. Keep the same closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l05_srp9 as small, l06_srp72 as large
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class AluFirst(Component):
    source = "Borrow 1/(U T) Alu loading from l05_srp9 regardless of S-domain occupancy."
    rna: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * rna * pair,
                 per_cycle=[move(1, rna, core), spend(1, pair)], publish_extent=True)


rna = cell.stock(nucleus, "unbound_7sl", U)
partial = cell.stock(nucleus, "7sl_srp68", U)
parts: tuple[Component, ...] = (
    AluFirst(rna=rna, pair=small.imported, core=large.core),
    large.LargeSrpModule(core=rna, first=large.first, second=large.second,
                         partial=partial, complete=small.precursor).named("srp68_first"),
    Access(pool=rna).named("unbound_7sl_access"),
    Access(pool=small.imported).named("srp9_14_nuclear_access"),
    Access(pool=large.first).named("srp68_access"),
    Access(pool=large.second).named("srp72_access"),
)
start: dict[Stock, Quantity] = {rna: 0 * U, partial: 0 * U}

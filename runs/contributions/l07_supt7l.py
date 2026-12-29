"""O94864. PMC1087738 links SPT7L association with TAF10 import.
doi:10.1038/s41594-021-00682-7 locates both in the human SAGA core.
Assume one pair commits to an otherwise ready nuclear SAGA
complement, including TADA2B but lacking KAT2A. Use l07_atac
exchange to obtain KAT2A without adding another enzyme source.

Compare a SUPT7L pulse at fixed TAF10 RNA and TAF8. Follow remaining
TAF8-TAF10 for TFIID, and, with ATAC supplied, recovery of KAT2A
into SAGA and K9 acetylation. One TAF10 and one SUPT7L enter each
pair and completed complement. Existing assembled SAGA supply and
loss include their own copies. Ignore free SUPT7L turnover over
the short import pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l04_taf8_10 import ten
from runs.contributions.l07_atac import released
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class SptPair(NucleosomeContact):
    source = "Borrow TAF8-TAF10 1/(U T) capture and 2 T residence."


class SptImport(Component):
    source = "Assume 1 T transport and 1/(U T) completion as for TFIID modules. Import machinery buffered."
    pair: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    import_rate = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=pair, target=nuclear, rate=import_rate * pair)
    assemble = cycle(rate=association * nuclear * remainder,
                     per_cycle=[move(1, remainder, complete), spend(1, nuclear)], publish_extent=True)


free = cell.stock(cytosol, "free_supt7l", U)
pair = cell.stock(cytosol, "supt7l_taf10", U)
imported = cell.stock(nucleus, "imported_supt7l_taf10", U)
remainder = cell.stock(nucleus, "saga_complement_without_supt7l_taf10", U)
parts: tuple[Component, ...] = (
    SptPair(reader=free, free=ten, bound=pair),
    RemodelerAccess(pool=pair).named("supt7l_taf10_access"),
    SptImport(pair=pair, nuclear=imported, remainder=remainder, complete=released),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, pair, imported, remainder)}

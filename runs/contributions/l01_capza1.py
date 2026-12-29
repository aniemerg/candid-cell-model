"""At fixed CAPZB and end capacity compare CapG occupancy and elongation
as CAPZA1 varies. Both dimer and cap hold one of each chain. Each cap
also holds one existing terminal polymer unit and one barbed end.
Use a closed soluble pulse excluding preassembled WASH. Hepatocyte
totals and hour lifetimes do not specify available chains or model T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_capg import vacant, filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CapZAssembly(SkaPairing):
    source = (
        "P52907 and NCBI Gene 832 human heterodimer. Assume 1/(U T) "
        "pairing and 0.5/T escape only when unbound to actin."
    )


class CapZProtection(Component):
    source = (
        "UniProt P52907 calcium-independent barbed end protection. "
        "Match saturated CapG capture 1/(U^2 T) and release 0.25/T "
        "to isolate calcium dependence. Use same one-unit footprint."
    )
    complexed: Stock = reads_amount(U)
    end: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    cap = cycle(rate=capture * end * complexed * actin,
                per_cycle=[move(1, end, protected), spend(1, actin), spend(1, complexed)],
                publish_extent=True)
    uncap = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, end), form(1, actin), form(1, complexed)])


alpha, beta, dimer, cap = states = tuple(cell.stock(cytosol, key, U) for key in
    ("free_capza1", "free_capzb", "capza1_capzb", "capza1_capzb_terminal_actb"))
parts: tuple[Component, ...] = (
    CapZAssembly(first=alpha, second=beta, pair=dimer),
    Access(pool=dimer).named("capz_dimer_access"),
    CapZProtection(complexed=dimer, end=vacant, actin=filament, protected=cap),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""A soluble CRY-PER-CK1delta route to promoter displacement.

R-HSA-9922269 and PMID 33443219. Resolve preassembly before docking
as an alternative to PER and kinase arrival on promoter-bound CRY.
Reuse the same priming assumption and rapid traffic convention as
l07_ck1clock. Formation temporarily withdraws free repressor proteins
from bulk feedback. Productive binding consumes one acetylated,
CRY-free SIRT1 promoter and enters the existing displacement sequence.

The soluble trimer holds one of each partner. Both entry routes yield
the same recruited stock. Dissociation from there can leave a blocked
promoter and free PER and kinase, releasing CRY only on subsequent
unblocking. Neither binding route itself spends ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_ck1clock import kinase, recruited
from runs.contributions.l07_clock import cry, per
from runs.contributions.l07_clockac import modified
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class RepressorAssembly(Component):
    source = "R-HSA-9922269. Lump assembly order and nuclear arrival at existing CK1 recruitment scale."
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=k * first * second * enzyme,
                 per_cycle=[spend(1, first), spend(1, second), spend(1, enzyme), form(1, complexed)])
    release = cycle(rate=off * complexed,
                    per_cycle=[spend(1, complexed), form(1, first), form(1, second), form(1, enzyme)])


class RepressorDocking(BAF45Binding):
    source = "Borrow CRY 1/(U T) capture and 2 T dissociation timescale for intact release."


trimer = cell.stock(nucleus, "soluble_cry_per_ck1delta", U)
parts: tuple[Component, ...] = (
    RepressorAssembly(first=cry, second=per, enzyme=kinase, complexed=trimer),
    RepressorDocking(scaffold=modified, partner=trimer, assembled=recruited),
    RemodelerAccess(pool=trimer).named("clock_trimer_access"),
)
start: dict[Stock, Quantity] = {trimer: 0 * U}

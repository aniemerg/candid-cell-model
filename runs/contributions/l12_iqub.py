"""Q8NA54. PMID 36355624 and PMC11755891 support an IQUB
requirement at RS1 in mammalian flagella. Transfer to a conditional
human motile axoneme. Assume one IQUB per RS1 and an accessible
A-tubule position in the aligned CCDC39/40 repeat. Resolve a route
for RS1 arriving before RS2 and RS3, retaining existing pooled
matching for the background with implicit anchoring factors.

At fixed ARMC2 deliveries vary free IQUB. Compare unpaired RS1,
completed spokes and inner arm vacancies. Count docked in IQUB,
RS1 and aligned repeat totals. After completion count retained as
IQUB only, with the three spokes and repeat pooled as usual.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_armc2 import one, pair
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_ccdc39 import aligned, vacancy
from runs.contributions.l12_spokes import spokes
from runs.nuclear_inventory import cell


class FirstSpoke(Component):
    source = __doc__
    iq: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    repeat: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    # Borrow 1 T insertion and matching at unit inputs. Assume
    # 2 T escape until complete and two unit demands per T.
    limit = parameter(2 / T, nonnegative=True)
    first_access = share(one, capacity=limit * one, grant=proportional)
    pair_access = share(pair, capacity=limit * pair, grant=proportional)
    exits = share(docked, capacity=limit * docked, grant=proportional)
    bind = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    match = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=bind * iq * one * repeat,
                 per_cycle=[move(1, repeat, docked), spend(1, iq), spend(1, one)])
    release = cycle(rate=off * docked,
                    per_cycle=[move(1, docked, repeat), form(1, iq), form(1, one)])
    finish = cycle(rate=match * docked * pair, publish_extent=True,
                   per_cycle=[move(1, docked, complete), spend(1, pair),
                              form(1, retained), form(1, vacancy)])


iq = cell.stock(cilium, "free_iqub", U)
docked = cell.stock(cilium, "aligned_iqub_rs1", U)
retained = cell.stock(cilium, "installed_iqub", U)
parts: tuple[Component, ...] = (
    FirstSpoke(iq=iq, one=one, pair=pair, repeat=aligned, docked=docked,
               retained=retained, complete=spokes, vacancy=vacancy),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (iq, docked, retained)}

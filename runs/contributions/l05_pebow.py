"""CPX-2846, PMID 17353269 mammalian localization and 32S processing.
Use one of each subunit as a minimal occupancy assumption. Trap
BOP1 transiently with cytosolic WDR12. PES1-bound BOP1 enters
nucleoli and recruits independently imported WDR12. Treat the
components as a finite pulse with no interphase renewal. At fixed
BOP1 vary PES1 and follow WDR12 distribution and delivery of 32S
to the existing rixosome and NOL9. Reallocate the selected precursor
from l05_processome.remainder, no additional large coding set.
PeBoW is a reusable maturation factor, not the ITS2 nuclease.
Assume 1/T unit-input steps, 2 T trap residence and 2/T shared use."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import share, proportional, flow
from runs.nuclear_inventory import nucleus
from runs.contributions.l05_tex10 import active as rixosome, reaction as rix
from runs.contributions.l04_nol9 import hydroxyl


class PeBoW(Component):
    source = __doc__
    bop: Stock = reads_amount(U)
    wdr: Stock = reads_amount(U)
    pes: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    rixosome: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    bop_access = share(bop, capacity=ceiling * bop, grant=proportional)
    wdr_access = share(wdr, capacity=ceiling * wdr, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    trap = cycle(rate=association * wdr * bop,
                 per_cycle=[spend(1, wdr), spend(1, bop), form(1, stalled)])
    split = cycle(rate=escape * stalled,
                  per_cycle=[spend(1, stalled), form(1, wdr), form(1, bop)])
    enter_pair = cycle(rate=association * pes * bop,
                       per_cycle=[spend(1, pes), spend(1, bop), form(1, pair)])
    enter_wdr = flow(source=wdr, target=imported, rate=transit * wdr)
    assemble = cycle(rate=association * pair * imported,
                     per_cycle=[spend(1, pair), spend(1, imported), form(1, complete)])
    bind = cycle(rate=association * complete * precursor,
                 per_cycle=[spend(1, complete), spend(1, precursor), form(1, occupied)])
    cleave = cycle(rate=rix.cleavage * rixosome * occupied,
                   per_cycle=[spend(1, occupied), form(1, complete), form(1, product)],
                   publish_extent=True)


bop = cell.stock(cytosol, "free_bop1", U)
wdr = cell.stock(cytosol, "free_wdr12", U)
pes = cell.stock(cytosol, "free_pes1", U)
stalled = cell.stock(cytosol, "bop1_wdr12", U)
pair = cell.stock(nucleus, "pes1_bop1", U)
imported = cell.stock(nucleus, "free_wdr12", U)
complete = cell.stock(nucleus, "pebow", U)
precursor = cell.stock(nucleus, "pebow_eligible_32s", U)
occupied = cell.stock(nucleus, "pebow_32s", U)
reaction = PeBoW(
    bop=bop,
    wdr=wdr,
    pes=pes,
    stalled=stalled,
    pair=pair,
    imported=imported,
    complete=complete,
    precursor=precursor,
    occupied=occupied,
    rixosome=rixosome,
    product=hydroxyl,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    bop: 0 * U,
    wdr: 0 * U,
    pes: 0 * U,
    stalled: 0 * U,
    pair: 0 * U,
    imported: 0 * U,
    complete: 0 * U,
    precursor: 0 * U,
    occupied: 0 * U,
}

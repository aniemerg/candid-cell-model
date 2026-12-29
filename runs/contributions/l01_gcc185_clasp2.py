"""PMID 17543864. GCC185 recruits CLASP at the trans-Golgi
network and supports anchoring of nascent microtubules. Select
CLASP2 in an interphase Golgi-proximal minus-end pulse. Compare
CAMSAP2 attachment and cortical protection at varying MPR traffic.
Count one GCC185 site and one CLASP2 per complex. The final state
also holds one existing end and one terminal lattice dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_clasp2 import free
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rhobtb3 import gcc185
from runs.contributions.l12_camsap2 import end, polymer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TransGolgiClasp(SkaPairing):
    source = (
        "Assume one local allocation per GCC185 tethering site, "
        "temporarily excluding carrier traffic without inferring "
        "overlapping epitopes. Borrow myomegalin recruitment scales "
        "of 1/(U T) association and 0.5/T dissociation."
    )


class TransGolgiRetention(Component):
    source = (
        "Borrow CAMSAP2 patch residence of 4 T and 1 T encounter "
        "at unit inputs. Restrict to previously formed ends. No "
        "additional gamma-ring activity or dimer incorporation."
    )
    anchor: Stock = reads_amount(U)
    vacancy: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=capture * anchor * vacancy * lattice,
                 per_cycle=[move(1, anchor, held), spend(1, vacancy), spend(1, lattice)],
                 publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, anchor), form(1, vacancy), form(1, lattice)])


pair = cell.stock(cytosol, "tgn_gcc185_clasp2", U)
held = cell.stock(cytosol, "tgn_gcc185_clasp2_minus_end", U)
parts: tuple[Component, ...] = (
    TransGolgiClasp(first=gcc185, second=free, pair=pair),
    Access(pool=gcc185).named("gcc185_site_access"),
    Access(pool=pair).named("gcc185_clasp2_access"),
    TransGolgiRetention(anchor=pair, vacancy=end, lattice=polymer, held=held),
)
start: dict[Stock, Quantity] = {pair: 0 * U, held: 0 * U}

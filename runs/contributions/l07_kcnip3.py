"""Q9Y2W7. PMID 10078534 reports calcium-sensitive repression
of c-fos by DREAM. Use the magnesium-replete model of PMID 15746104
with two calcium per chain and loss of recognition on dimerization.
Contrast with three calcium without magnesium (PMID 11535596).
Represent DNA binding by a single competent monomer equivalent
per effective footprint. Exclude cooperative and low-affinity sites.

Compare a nuclear DREAM pulse at two available calcium levels in
a neuronal context. Assume rapid calcium exchange through pores.
Only after spontaneous DNA release can calcium capture reduce
rebinding. Promoter occupancy competes for the existing TOX3 and
ELK1 initiation slot, without implying overlapping motifs. Follow
FOS RNA delivery and JUN capture. Count two KCNIP3 per dimer,
two calcium per loaded chain and four per dimer. Free, bound
and loaded protein are conserved over the binding interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l04_tox3 import vacant
from runs.contributions.l07_e47 import E47Pairing
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class DreamLoad(Component):
    source = (
        "Pool sequential calcium binding into one reversible step. "
        "Assume 1/(U² T) capture and 0.5/T release with magnesium buffered."
    )
    available: Stock = reads_amount(U)
    ion: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    take = cycle(rate=association * available * ion * ion,
                 per_cycle=[move(1, available, loaded), spend(2, ion)])
    drop = cycle(rate=release * loaded, per_cycle=[move(1, loaded, available), form(2, ion)])


class DreamPair(E47Pairing):
    source = "Borrow E47 pairing 1/(U T) and 2 T dwell. Assume calcium-loaded monomers also inactive."


class DreamContact(NucleosomeContact):
    source = "Borrow ELK1 1/(U T) encounter and 2 T residence for an exposed DRE."


free, loaded, dimer, bound = (
    cell.stock(nucleus, key, U) for key in
    ("nuclear_kcnip3", "kcnip3_two_calcium", "kcnip3_dimer_four_calcium", "fos_dre_kcnip3")
)
parts: tuple[Component, ...] = (
    DreamLoad(available=free, ion=calcium, loaded=loaded),
    DreamPair(chain=loaded, dimer=dimer),
    DreamContact(reader=free, free=vacant, bound=bound),
    RemodelerAccess(pool=free).named("kcnip3_free_access"),
    RemodelerAccess(pool=loaded).named("kcnip3_loaded_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, loaded, dimer, bound)}

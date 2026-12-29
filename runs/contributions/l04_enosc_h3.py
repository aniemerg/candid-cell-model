"""R-HSA-427514 and PMID 18485871. The proposed SIRT1 and
SUV39H1 cascade is represented on optional flanking nucleosomes.
Assume K9 as the acetyl acceptor and one H3 site per opportunity.
Separate from the lumped promoter switch in l07_enosc. No second
debit on those promoters. Reserve active eNoSC during erasure, then
allow successive transfers by available eNoSC. Model H3K9me2 as
entering the existing shared reader and demethylase pool. No locus
identity after release.

Reassign a subset of bulk H3K9ac to local input. Compare equal
induced eNoSC with low and unit nuclear NAD for shared H3K9me2,
NML availability and histone H4 competition. Count one H3 in each
local form. Each fully processed site releases one nicotinamide,
one acetyl-ADPR and two SAH. Bound includes one intact eNoSC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l07_enosc as locus, l07_sirt1 as sirt, l07_setdb2 as k9
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class LocalErasure(Component):
    source = "Borrow SIRT1 H4 transfer delay of 2 T at unit NAD. Water buffered."
    held: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    erase = cycle(rate=activity * held * donor,
                  per_cycle=[move(1, held, available), move(1, donor, product),
                             form(1, enzyme), form(1, released)], publish_extent=True)


class LocalK9Transfer(k9.FinalMethyl):
    source = "Borrow SUV39H1 0.3/(U² T) rate in STK38 for each earlier methyl transfer."


acetyl, held, plain, mono = (
    cell.stock(nucleus, name, U) for name in (
        "rdna_flank_k9ac", "enosc_rdna_k9ac", "rdna_flank_k9", "rdna_flank_k9me1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=locus.enosc).named("enosc_flank_access"),
    Access(pool=held).named("enosc_flank_release"),
    # Match STK38 chromatin capture and release at 1/(U T) and 0.5/T.
    CapPartner(cap=acetyl, partner=locus.enosc, occupied=held,
               association=1 / (U * T)).named("enosc_flank_bind"),
    LocalErasure(held=held, enzyme=locus.enosc, available=plain, donor=sirt.nad,
                 product=sirt.acetyl_adpr, released=sirt.nicotinamide),
    *(LocalK9Transfer(enzyme=locus.enosc, substrate=before, product=after,
                      sam=k9.donor.sam, sah=k9.donor.sah).named(name)
      for name, before, after in (("enosc_first", plain, mono), ("enosc_second", mono, k9.me2))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (acetyl, held, plain, mono)}

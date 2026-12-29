"""CPX-1074, PMID 23273425. Resolve phosphorylated SF1 bound
to U2AF65 before substrate recognition. Add an optional unpaired
U2AF subunit cohort distinct from intact CPX-1921. Assume U2AF35
joins on RNA engagement before ordinary phospho-SF1 release.
Compare matched free U2AF65 pulses with limiting U2AF35 for
DDX46 input. Each binary pair reserves one doubly marked SF1.
Each completed E complex transfers one heterodimer into the existing
recycling pool. No added RNA, phosphorylation or U2 loading.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_sf1_spsp as phospho
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class PairedRecognition(Component):
    source = "Borrow phospho-SF1 effective 2/T capture at unit partners and U1 half response of 0.1 U."
    paired: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(2 / (U * U * T), nonnegative=True)
    commit = cycle(rate=association * paired * small * precursor * occupied / (occupied + 0.1 * U),
                   per_cycle=[spend(1, paired), spend(1, small), form(1, bound)], publish_extent=True)


large = cell.stock(nucleus, "unpaired_u2af65", U)
small = cell.stock(nucleus, "unpaired_u2af35", U)
paired = cell.stock(nucleus, "phospho_sf1_u2af65", U)
early = phospho.early
parts: tuple[Component, ...] = (
    # Assume 2/(U T) binding and 0.5/T release as for other nuclear readers.
    CapPartner(cap=large, partner=phospho.marked, occupied=paired).named("psf1_u2af65"),
    Access(pool=paired).named("psf1_u2af65_access"),
    Access(pool=small).named("u2af35_access"),
    PairedRecognition(paired=paired, small=small, precursor=early.af.tx.actb.precursor,
                      occupied=early.u1.actb_u1, bound=phospho.actb).named("actb_paired_sf1"),
    PairedRecognition(paired=paired, small=small, precursor=early.af.tx.aldh2.precursor,
                      occupied=early.u1.aldh2_u1, bound=phospho.aldh2).named("aldh2_paired_sf1"),
)
start: dict[Stock, Quantity] = {large: 0 * U, small: 0 * U, paired: 0 * U}

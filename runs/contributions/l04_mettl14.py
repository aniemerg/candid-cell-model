"""Q9HCE5, PMID 27281194. Human METTL3 is catalytic and METTL14
supports RNA recognition in the heterodimer. Allow reversible
association before recruitment by the supplemental WTAP pathway.
Keep basal delivery of complete machinery separate. Count one of
each protein in available pairs and each resulting WMM complex.
No independent methylation, ATP use or SAM debit by the scaffold.

Compare zero and 1 U free METTL14 at fixed METTL3, WTAP, VIRMA and
ZC3H13 for minor RNA methylation and competition for nuclear SAM.
Pulse of free assembly subunits. Completed writers retain existing loss.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_wtap import catalytic
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class WriterPair(CapPartner):
    source = "Assume 1 T capture at unit partners as for WTAP and 10 T residence as for WMM."


mettl3 = cell.stock(nucleus, "unpaired_mettl3", U)
mettl14 = cell.stock(nucleus, "free_mettl14", U)
parts: tuple[Component, ...] = (
    WriterPair(cap=mettl3, partner=mettl14, occupied=catalytic,
               association=1 / (U * T), dissociation=0.1 / T),
    Access(pool=catalytic).named("mettl3_mettl14_access"),
)
start: dict[Stock, Quantity] = {mettl3: 0 * U, mettl14: 0 * U}

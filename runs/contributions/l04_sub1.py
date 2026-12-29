"""PMID 11389848. Human PC4 binds CstF-64. The functional
antitermination evidence comes from yeast. Assume one PC4
temporarily occupies a CSTF2-bearing nuclear trimer before
processing commitment. Require release for H1-0 recruitment
or CstF hexamer formation. No direct effect on elongation or
cleavage chemistry assigned. Compare matched trimer input with
and without PC4 for H1-0 cleavage and FOS CPA recruitment.
Count one of each CstF subunit and one PC4 while held.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_cstf import trimer
from runs.contributions.l05_cap import CapPartner
from runs.nuclear_inventory import cell, nucleus


pc4 = cell.stock(nucleus, "available_sub1", U)
held = cell.stock(nucleus, "sub1_cstf_trimer", U)
# Borrow CPA capture at 1/(U T) and reversible 2 T residence.
# l04_h10_cleavage owns allocation of free trimer.
parts: tuple[Component, ...] = (
    CapPartner(cap=trimer, partner=pc4, occupied=held, association=1 / (U * T)).named("sub1_cstf"),
)
start: dict[Stock, Quantity] = {pc4: 0 * U, held: 0 * U}

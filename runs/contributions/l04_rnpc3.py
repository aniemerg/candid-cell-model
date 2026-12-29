"""Q96LT9, PMID 16096647. Human 65K binds U12 RNA and contacts
U11-associated 59K. Resolve its association with an otherwise ready
U12 particle. Assume 59K already present on U11. Full U12 pulses
and existing di-snRNPs already contain this protein. Permit exchange
only before U11 capture. Do not duplicate minor precursor commitment.

Compare 0.01 and 0.1 U RNPC3 with matched incomplete U12 and free
U11 for minor A complex and U5 recruitment. Include free U12,
di-snRNP, A, pre-B and B in the RNPC3 total alongside free protein.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l01_u12 as particles
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class BridgeLoading(CapPartner):
    source = "Borrow 1 T half depletion at 0.1 U from U11/U12 pairing and assume 10 T residence."


rnpc3 = cell.stock(nucleus, "available_rnpc3", U)
precursor = cell.stock(nucleus, "minor_u12_without_65k", U)
parts: tuple[Component, ...] = (
    Access(pool=particles.u12).named("rnpc3_u12_access"),
    BridgeLoading(cap=precursor, partner=rnpc3, occupied=particles.u12,
                  association=10 / (U * T), dissociation=0.1 / T),
)
start: dict[Stock, Quantity] = {rnpc3: 0 * U, precursor: 0 * U}

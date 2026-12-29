"""PMIDs 15029241, 15272311 and 20462495. Use direct RINT1:ZW10
pairing before incorporation into the NBAS-containing NRZ tether.
Treat the ER face as cytosolic and the two inputs as available
interphase fractions. No isolated ZW10:NBAS interaction required.

At matched extra NBAS and RINT1 vary ZW10 for ER-tethered UPF1 and
p24 delivery. Count one ZW10 per pair, NRZ and occupied tether.
Permit dissociation only before NBAS incorporation. Existing NRZ
and paired pulses are preassembled.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_nrz as tether
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


zw10 = cell.stock(cytosol, "interphase_zw10", U)
rint1 = cell.stock(cytosol, "er_available_rint1", U)
parts: tuple[Component, ...] = (
    # Borrow 1 T unit capture and 2 T mean residence from ER UPF1.
    CapPartner(cap=rint1, partner=zw10, occupied=tether.pair,
               association=1 / (U * T)).named("er_rint1_zw10_pair"),
    Access(pool=tether.pair).named("er_rint1_zw10_access"),
    # l01_rzz also draws free ZW10, into mitotic RZZ.
    Access(pool=zw10).named("free_zw10_access"),
)
start: dict[Stock, Quantity] = {zw10: 0 * U, rint1: 0 * U}

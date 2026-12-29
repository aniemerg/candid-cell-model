"""A finite shared WD-repeat protein pulse can bias two assemblies.

Q96EE3 and human cryo-EM PMC9464592. Count two WDR24:SEH1L, four
MIOS:SEH1L and two WDR59:SEC13 per GATOR2 cage. Count one NUP85:SEH1L
per Y assembly. Assume both routes access the same free subunits during
assembly, with stable products. Existing GATOR2 and Y pools retain their
original contents. The CASTOR1 response uses 1 U GATOR2 as reference.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_castor1 import free
from runs.contributions.l08_sec13 import sec13
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Seh1Allocation(Component):
    source = (
        "Count WDR24, MIOS and WDR59 in a 2:4:2 ratio. Treat "
        "GATOR2 partners as a supply set. Use 1 T at stoichiometric "
        "free subunit levels for one assembly, collapsing partial "
        "occupancies. Borrow the SEC13 allocation timescale."
    )
    seh: Stock = reads_amount(U)
    sec: Stock = reads_amount(U)
    y_partners: Stock = reads_amount(U)
    gator_partners: Stock = reads_amount(U)
    y: Stock = reads_amount(U)
    gator: Stock = reads_amount(U)
    pore_rate = parameter(1 / (U * T), nonnegative=True)
    cage_rate = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(seh, capacity=ceiling * seh, grant=proportional)
    pore = cycle(rate=pore_rate * seh * y_partners,
                 per_cycle=[spend(1, seh), move(1, y_partners, y)], publish_extent=True)
    cage = cycle(rate=cage_rate * gator_partners * (seh / (6 * U)) * (sec / (2 * U)),
                 per_cycle=[spend(6, seh), spend(2, sec), move(1, gator_partners, gator)],
                 publish_extent=True)


seh = cell.stock(cytosol, "free_seh1l", U)
nup85 = cell.stock(cytosol, "free_nup85", U)
pair = cell.stock(cytosol, "nup85_seh1l", U)
cages = cell.stock(cytosol, "wdr24_mios_wdr59_sets", U)
route = Seh1Allocation(seh=seh, sec=sec13, y_partners=nup85, gator_partners=cages,
                       y=pair, gator=free)
parts: tuple[Component, ...] = (route,)
# Vary SEH1L at fixed SEC13 and partner sets. Track Y completion and Rag
# reloading. One cage accounts for six SEH1L even after CASTOR1 binding.
start: dict[Stock, Quantity] = {seh: 0 * U, nup85: 0 * U, pair: 0 * U, cages: 0 * U}

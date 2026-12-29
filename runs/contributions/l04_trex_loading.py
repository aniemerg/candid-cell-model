"""Finite TREX access on spliced cap-bound RNA before NXF1 loading.

R-HSA-8849157. Human splicing-dependent recruitment near the cap
(PMID 17190602) supports CBC cargo as the substrate. Model the late
cotranscriptional interval using CBC residence as proxy. Assume half
of CBC-bound Am messages at each instant are spliced and EJC-positive
as in the original TAP loading assumption. The EJC is a cargo attribute.
Count one TREX scaffold equivalent with ALY and THO, with transient
DDX39B engagement and departure lumped into capture. Do not count
the unrelated pore-associated TREX-2 stock as available here.

Compare 0.1 and 1 U TREX at matched Am and NXT1 pulses. Follow SRRT
capture and TAP delivery into the DDX19B pore queue. Free plus bound
scaffold stays constant because either abort or TAP returns the unit.
Include bound RNA in cap and CBC totals. No new RNA source.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l09_srrt as cbc
from runs.nuclear_inventory import cell, nucleus


class TrexCapture(Component):
    source = (
        "R-HSA-8849157. Borrow SRRT 1/T unit encounter and release. "
        "Assume 2/T shared access ceiling like TAP for abort vs loading."
    )
    free: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    eligible = parameter(0.5, within=(0, 1))
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(bound, capacity=ceiling * bound, grant=proportional)
    recruit = cycle(
        rate=eligible * capture * free * cargo,
        per_cycle=[spend(1, free), spend(1, cargo), form(1, bound)],
        publish_extent=True,
    )
    abort = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, free), form(1, cargo)],
    )


free = cell.stock(nucleus, "available_trex_scaffold", U)
bound = cell.stock(nucleus, "cbc_am_ejc_trex", U)
recruitment = TrexCapture(free=free, cargo=cbc.bound, bound=bound)
parts: tuple[Component, ...] = (recruitment,)
start: dict[Stock, Quantity] = {free: 1 * U, bound: 0 * U}

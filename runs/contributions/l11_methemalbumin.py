"""Albumin-bound ferriheme feeds existing LRP1 and HRG1 handling.

At equal total external heme compare a preloaded albumin pulse to a
free pulse with limiting hemopexin. Include bound in both albumin
and heme balances. Transfer restores albumin without consuming LRP1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_a1m import outside, hpx, loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FerrihemeTransfer(Component):
    source = (
        "Reactome R-HSA-2168887. PMID 971416 purified proteins and human "
        "serum, negligible reverse exchange. Treat external heme b as "
        "ferriheme in this pulse with one high-affinity site per stable "
        "carrier. Lump dissociation and recapture into net transfer. "
        "Borrow A1M binding and 2/T access, assume transfer 0.25/T "
        "at 1 U hemopexin, slower than unit LRP1 uptake."
    )
    free: Stock = reads_amount(U)
    albumin: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(acceptor, capacity=limit * acceptor, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    exchange = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * free * albumin,
                 per_cycle=[move(1, albumin, bound), spend(1, free)], publish_extent=True)
    transfer = cycle(rate=exchange * bound * acceptor,
                     per_cycle=[move(1, bound, albumin), move(1, acceptor, complexed)], publish_extent=True)


albumin = cell.stock(cytosol, "external_albumin", U)
bound = cell.stock(cytosol, "external_methemalbumin", U)
parts: tuple[Component, ...] = (
    FerrihemeTransfer(free=outside, albumin=albumin, bound=bound, acceptor=hpx, complexed=loaded),
)
start: dict[Stock, Quantity] = {albumin: 0 * U, bound: 0 * U}

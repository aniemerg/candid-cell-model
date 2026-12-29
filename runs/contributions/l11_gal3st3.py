"""Divert a subset of B4GALT1 products before sialylation and exit.

Compare ST3GAL4 priming and PAP yield with active GAL3ST3 absent.
Both new pools hold one glycopeptide and one sulfate. Golgi PAPS and
terminal sites use their existing shared access rules.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l02_gal3st1 import pap, paps
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_b4galt1 import processed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GalactoseSulfation(Component):
    source = (
        "Q96A11 PMID 14701868 cloned GAL3ST3 favors terminal type II "
        "LacNAc on N-glycans. Reported Km 0.87 mM on a mannose-based "
        "acceptor and 0.74 mM on a substituted core analog. Select the "
        "N-linked interpretation with one accessible end, assuming "
        "1 mM equivalent per U and borrowing 0.87 U midpoint. Assume "
        "one turnover/T at unit donor and saturating sites, buffered "
        "protons and 2 T exit as in B4GALT1."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    dispatch = parameter(0.5 / T, nonnegative=True)
    sulfate = cycle(rate=activity * enzyme * donor * site / (site + 0.87 * U),
                    per_cycle=[move(1, donor, spent), move(1, site, marked)], publish_extent=True)
    secrete = flow(source=marked, target=outside, rate=dispatch * marked, publish_total=True)


enzyme = golgi_stock("active_gal3st3")
marked = golgi_stock("glycopeptide_3_sulfo_lacnac")
outside = cell.stock(cytosol, "secreted_glycopeptide_3_sulfo_lacnac", U)
route = GalactoseSulfation(enzyme=enzyme, donor=paps, spent=pap, site=processed,
                           marked=marked, outside=outside)
supply = synthesis(enzyme, 0.02 * U / T, source="Assume steady unit Golgi supply.")
loss = degradation(enzyme, 0.02 / T, source="Borrow GAL3ST4 50 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U, marked: 0 * U, outside: 0 * U}

"""Conditional developing axon. Compare tubulin sequestration at
matched total Rac1, PAK1 and STMN1 and varying DOCK7. Include the
nucleotide-free intermediate in Rac and GEF totals. Count one phosphate
per marked stathmin until reset. Bound T2S must dissociate before marking.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_bmp_pak import pak
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_stmn1 import free
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AxonalExchange(Component):
    source = (
        "Q96N67, PMID 16982419, DOCK7-dependent Rac activation and "
        "stathmin phosphorylation during neuronal polarization. Resolve "
        "GDP release and GTP loading with one retained GEF, assume "
        "forward exchange on a GTP-rich pulse. Borrow Kalirin 1 T "
        "at unit inputs per step. PMID 14645234 supports direct PAK1 "
        "transfer in vitro. Assume other Rac outputs permissive and "
        "rapid activation at 1 U Rac-GTP midpoint. Treat loss of T2S "
        "capture as complete until buffered reset after 4 T. Borrow "
        "l01_bmp_pak catalytic scale. No direct DOCK7 kinase activity."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    stathmin: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gef, capacity=ceiling * gef, grant=proportional)
    substrate = share(stathmin, capacity=ceiling * stathmin, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    load = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.25 / T, nonnegative=True)
    open_site = cycle(rate=capture * gef * resting,
                      per_cycle=[move(1, resting, empty), spend(1, gef), form(1, released)])
    activate = cycle(rate=load * empty * donor,
                     per_cycle=[move(1, empty, signal), spend(1, donor), form(1, gef)])
    inhibit = cycle(rate=transfer * kinase * stathmin * atp * signal / (1 * U + signal),
                    per_cycle=[move(1, stathmin, marked), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=reset * marked, per_cycle=[move(1, marked, stathmin), form(1, pi)])


gef = cell.stock(cytosol, "axonal_active_dock7", U)
empty = cell.stock(cytosol, "dock7_nucleotide_free_rac1", U)
marked = cell.stock(cytosol, "pak_marked_stmn1", U)
parts: tuple[Component, ...] = (
    AxonalExchange(gef=gef, resting=inactive, empty=empty, signal=rac, donor=gtp, released=gdp,
                   kinase=pak, stathmin=free, marked=marked, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(gef, 0 * U / T, source="Optional axonal DOCK7 supply."),
    degradation(gef, 0.1 / T, source="Borrow Kalirin lifetime for free GEF."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (gef, empty, marked)}

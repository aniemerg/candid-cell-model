"""Neurokinin B temporarily removes Gq from competing surface receptors.

Compare equal NKA and resting Gq with and without an NKB pulse in a
TACR3-positive cohort. Count ternary toward NKB, receptor and Gq totals,
and its bound GDP toward guanine. Existing Gq-GTP drives PLC and recycles.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l09_mrgprx4 import active, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeurokininBCapture(Component):
    source = (
        "P29371 GO:0007209 and Reactome R-HSA-380095. PMID 37391393 "
        "resolves NKB-NK3R-Gq by cryo-EM. Assume a GDP-retaining encounter "
        "before exchange, lump nucleotide-free intermediates into exchange. "
        "Borrow TACR2 binding and release scales for both encounters. "
        "Assume exchange matches association at unit donor, and allow "
        "two competing departures per T. No measured kinetic calibration."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    occupied_access = share(bound, capacity=ceiling * bound, grant=proportional)
    coupled_access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    bind = cycle(rate=association * ligand * receptor,
                 per_cycle=[spend(1, ligand), move(1, receptor, bound)])
    unbind = cycle(rate=release * bound,
                   per_cycle=[form(1, ligand), move(1, bound, receptor)])
    capture = cycle(rate=association * bound * inactive,
                    per_cycle=[spend(1, inactive), move(1, bound, ternary)])
    escape = cycle(rate=release * ternary,
                   per_cycle=[form(1, inactive), move(1, ternary, bound)])
    exchange = cycle(rate=activation * ternary * donor,
                     per_cycle=[move(1, ternary, bound), form(1, engaged),
                                move(1, donor, displaced)], publish_extent=True)


# Index the extracellular ligand at the cytosolic interface as for TACR2.
peptide = cell.stock(cytosol, "outside_neurokinin_b", U)
surface = cell.stock(cytosol, "surface_tacr3", U)
occupied = cell.stock(cytosol, "nkb_tacr3", U)
coupled = cell.stock(cytosol, "nkb_tacr3_gnaq_gdp", U)
parts: tuple[Component, ...] = (
    NeurokininBCapture(ligand=peptide, receptor=surface, bound=occupied, ternary=coupled,
                       inactive=resting, engaged=active, donor=gtp, displaced=gdp),
    # NKB is also taken by TACR2 in l05_tac3. One policy, owned here.
    Access(pool=peptide).named("l01_outside_nkb_access"),
)
start: dict[Stock, Quantity] = {
    peptide: 0 * U, surface: 0 * U, occupied: 0 * U, coupled: 0 * U,
}

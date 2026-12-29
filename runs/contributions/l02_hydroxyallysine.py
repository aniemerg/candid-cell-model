"""Finite extracellular LOX can serve distinct telopeptide cohorts.

Reactome R-HSA-2395340 and PMID 5246001. Introduce a separate pulse
of hydroxylated type I fibril sites, already processed and adjacent
to a finite set of helical hydroxylysines in the same matrix. Count
divalent products through initial condensation, leaving rearrangement
and mature crosslinks unresolved. PMID 15050904 characterizes distinct
forms in human bone. No assumption that all tissues use this pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_bmp1 import ammonia, oxidase, peroxide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxylysineCrosslink(Component):
    source = (
        "Borrow 1/(U T) BMP1 module scale for productive capture of its "
        "free active LOX. Retain copper during an illustrative 1 T catalytic "
        "delay. Assume buffered O2 and water. Match l02_aldol encounter "
        "rate for spontaneous linkage of aligned partners."
    )
    enzyme: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    helix: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    catalysis = parameter(1 / T, nonnegative=True)
    encounter = parameter(0.25 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * enzyme * tip,
                 per_cycle=[move(1, tip, occupied), spend(1, enzyme)])
    oxidize = cycle(rate=catalysis * occupied,
                    per_cycle=[move(1, occupied, aldehyde), form(1, enzyme),
                               form(1, ammonia), form(1, peroxide)], publish_extent=True)
    condense = cycle(rate=encounter * aldehyde * helix,
                     per_cycle=[move(1, aldehyde, linked), spend(1, helix)], publish_extent=True)


tip = cell.stock(cytosol, "collagen_i_telopeptide_hyl", U)
occupied = cell.stock(cytosol, "extracellular_lox_collagen_i_hyl", U)
aldehyde = cell.stock(cytosol, "collagen_i_hydroxyallysine", U)
helix = cell.stock(cytosol, "collagen_i_helix_hyl", U)
linked = cell.stock(cytosol, "collagen_i_divalent_hyl_link", U)
route = HydroxylysineCrosslink(enzyme=oxidase, tip=tip, occupied=occupied, aldehyde=aldehyde,
                               ammonia=ammonia, peroxide=peroxide, helix=helix, linked=linked)
parts: tuple[Component, ...] = (route,)
# Add matched tip and helix pulses with fixed pro-LOX and compare the
# earlier lysine oxidation extent. Occupied counts one copper and one tip.
# Tip + occupied + aldehyde + linked and helix + linked remain fixed.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tip, occupied, aldehyde, helix, linked)}

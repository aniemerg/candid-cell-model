"""MAR01816. At matched DCT compare oxygen left for TYR after
KIF13A delivery. Retain nine carbons per oxidized unit. Stop at
the quinone before heterogeneous melanin polymerization.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_dct import dhica
from runs.contributions.l06_tyr import melanosome, oxygen
from runs.contributions.l12_ap1g1 import distal
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CarboxyindoleOxidation(Component):
    source = (
        "P17643 PMID 28661582 recombinant human TYRP1 oxidizes DHICA "
        "when loaded with copper but not zinc. Assume a stable preloaded "
        "fraction of delivered enzyme, unknown in vivo so no activity "
        "by default. Borrow l05_dhi 1 U substrate and oxygen midpoints "
        "and 1/T turnover per pair at permissive acidity. Buffer water."
    )
    delivered: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    copper_fraction = parameter(0, within=(0, 1))
    turnover = parameter(1 / T, nonnegative=True)
    _active = copper_fraction * delivered
    oxidize = cycle(
        rate=turnover * _active * substrate / (1 * U + substrate) * oxygen / (1 * U + oxygen),
        per_cycle=[move(2, substrate, product), spend(1, oxygen)], publish_extent=True,
    )


quinone = cell.stock(melanosome, "indole_5_6_quinone_2_carboxylate", U)
parts: tuple[Component, ...] = (
    CarboxyindoleOxidation(delivered=distal, substrate=dhica, oxygen=oxygen, product=quinone),
    degradation(distal, 0.1 / T, source="AP-1 supplies TYRP1. Assume DCT-like 10 T residence."),
)
start: dict[Stock, Quantity] = {quinone: 0 * U}

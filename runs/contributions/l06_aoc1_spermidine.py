"""Compare OCT1 and SLC22A16 uptake at matched extracellular
spermidine with or without AOC1. Conserve three nitrogen atoms
between monoaldehyde 1 and ammonium. Exclude a second oxidation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_aoc1_spermine import ExternalPolyamineTurnover, active, oxygen, ammonium, px
from runs.contributions.l08_slc22a16 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpermidineTurnover(ExternalPolyamineTurnover):
    source = (
        "MAR06942 RHEA:59605. UniProt P19801 PMID 12072962. Select "
        "one terminal oxidation and assume dilute 0.025/(U² T) "
        "as for spermine. No relative regioselectivity inferred. "
        "Buffer water and protonation."
    )


product = cell.stock(cytosol, "outside_spermidine_monoaldehyde_1", U)
parts: tuple[Component, ...] = (
    SpermidineTurnover(enzyme=active, substrate=bath, gas=oxygen, carbonyl=product,
                       nitrogen=ammonium, peroxide=px.peroxide),
)
start: dict[Stock, Quantity] = {product: 0 * U}

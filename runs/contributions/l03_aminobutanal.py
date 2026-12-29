"""Human-GEM MAR04688, RHEA:19106. UniProt P05091 assigns
4-aminobutanal oxidation to ALDH2 by similarity. Select NAD+
as for other ALDH2 substrates. Model only accessible open-chain
aldehyde already present in the matrix. Do not assume delivery
from cytosolic putrescine or a fixed pyrroline partition.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_abat import gaba
from runs.contributions.l03_oxidation import AldehydeOxidation, tetramer, nad, nadh
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AminobutanalOxidation(AldehydeOxidation):
    source = (
        "Borrow generic 0.4/(U² T) per assembled tetramer for a dilute "
        "pulse. No measured human aminoaldehyde selectivity assumed. "
        "Buffer water and protons."
    )


aldehyde = cell.stock(matrix, "4_aminobutanal", U)
parts: tuple[Component, ...] = (
    AminobutanalOxidation(enzyme=tetramer, substrate=aldehyde, product=gaba,
                          oxidized=nad, reduced=nadh),
)
# At matched pulse vary matrix NAD+. Each C4 reaching ABAT yields
# one NADH before transamination and retains one amino nitrogen.
start: dict[Stock, Quantity] = {aldehyde: 0 * U}

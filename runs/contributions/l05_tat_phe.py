"""Human-GEM MAR06725, RHEA:25155. Choose the cytosolic TAT
alternative. PMID 21153519 purified mouse TAT accepts phenylalanine
as donor and phenylpyruvate as acceptor. Transfer that substrate
breadth as a hypothesis to the same PLP-loaded human enzyme used
in l05_tat. Neither mitochondrial GOT2 nor its product is imported.

At matched LAT1 input vary the cytosolic 2-oxoglutarate/glutamate
ratio. Compare PAH consumption and phenylalanyl-tRNA charging.
Each net forward transfer swaps one amino group between the C9
and C5 pools. Reverse transfer replenishes available phenylalanine.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_got2_phe import AromaticExchange
from runs.contributions.l05_spr import phe
from runs.contributions.l05_tat import tat, keto, glutamate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TatPhenylalanine(AromaticExchange):
    source = (
        "Borrow the dilute GOT2 aromatic side coefficients of 0.01/(U² T) "
        "both ways, 2% of the illustrative tyrosine values. Assume "
        "negligible enzyme saturation and a unit equilibrium quotient."
    )


phenylpyruvate = cell.stock(cytosol, "phenylpyruvate", U)
parts: tuple[Component, ...] = (
    TatPhenylalanine(enzyme=tat, amino=phe, keto=phenylpyruvate, akg=keto, glu=glutamate),
)
start: dict[Stock, Quantity] = {phenylpyruvate: 0 * U}

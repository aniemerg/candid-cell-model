"""Human-GEM MAR01616. Select the proposed GOT2 branch in the
matrix and leave cytosolic TAT separate. Use existing PLP-loaded
GOT2. Resolve both directions in a finite aromatic substrate pulse
without assuming transport or a basal phenylalanine source.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_got2 import active, alpha_ketoglutarate, glutamate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class AromaticExchange(Component):
    source = (
        "Assume dilute side activity at 1% of the GOT2 unit "
        "aspartate synthesis coefficient. Choose symmetric rates "
        "pending a specific equilibrium measurement. Do not apply "
        "the aspartate equilibrium constant to this pair."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    akg: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    forward = parameter(0.01 / (U * U * T), nonnegative=True)
    reverse = parameter(0.01 / (U * U * T), nonnegative=True)
    donate = cycle(rate=forward * enzyme * amino * akg,
                   per_cycle=[move(1, amino, keto), move(1, akg, glu)], publish_extent=True)
    accept = cycle(rate=reverse * enzyme * keto * glu,
                   per_cycle=[move(1, keto, amino), move(1, glu, akg)], publish_extent=True)


phe = cell.stock(matrix, "phenylalanine", U)
keto = cell.stock(matrix, "phenylpyruvate", U)
parts: tuple[Component, ...] = (
    AromaticExchange(enzyme=active, amino=phe, keto=keto, akg=alpha_ketoglutarate, glu=glutamate),
)
# Phe plus phenylpyruvate stays fixed. Net Phe loss adds one
# glutamate for EARS2 and consumes one C5 substrate of OGDH.
start: dict[Stock, Quantity] = {phe: 0 * U, keto: 0 * U}

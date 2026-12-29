"""Compare cysteate and sulfopyruvate inputs at fixed GOT1.
The former consumes AKG available to BBOX1, the latter glutamate
available to GCL. Both conserve the C3 sulfonate backbone and the
sum of glutamate and cysteate amino groups. No spontaneous sulfite
release as in the separate cysteinesulfinate pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l08_vglut1 import glutamate
from runs.contributions.l10_got1 import CytosolicAspartateTransfer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CysteateTransfer(CytosolicAspartateTransfer):
    source = (
        "Human-GEM MAR08066 proposes cytosolic GOT1 and reversibility. "
        "PMID 3740406 shows cysteate donation with rat mitochondrial "
        "enzyme only. Treat human GOT1 activity here as conditional. "
        "Reuse the amino donor and keto acid ports for the C3 pair. "
        "Assume dilute side activity 0.1/T at unit substrates, a tenth "
        "of the GOT1 reference reverse coefficient, with neutral unit "
        "equilibrium quotient pending sulfonate-specific energetics."
    )


cysteate = cell.stock(cytosol, "l_cysteate", U)
sulfopyruvate = cell.stock(cytosol, "3_sulfopyruvate", U)
route = CysteateTransfer(enzyme=active, aspartate=cysteate, akg=keto, glutamate=glutamate,
                         oaa=sulfopyruvate, turnover=0.1 / T, equilibrium=1)
parts: tuple[Component, ...] = (route,)
# Closed comparison cohort remains absent until one side is supplied.
start: dict[Stock, Quantity] = {cysteate: 0 * U, sulfopyruvate: 0 * U}

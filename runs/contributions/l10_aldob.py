"""Cytosolic ALDOB with competing fructose substrates.

P05062 GO:0004332 and GO:0061609, human UniProt P05062 catalytic activity
(PMID 10970798). Only the bisphosphate route creates phosphorylated
glyceraldehyde. Both yield one DHAP per hexose. Assume forward operation
with product clearance outside the catalytic law. ALDOA coexpression is
illustrative. l10_fbp2 supplies the shared bisphosphate allocation.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from runs.contributions.l10_fbp2 import fbp, dhap, gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AldolaseB(Component):
    source = (
        "Use a common competitive denominator. Assume equivalent turnover "
        "of 1/T and half saturation at 1 U for each donor in isolation, "
        "matching the ALDOA reference request at 1 U bisphosphate."
    )
    active: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    bis: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km_mono = parameter(1 * U, within=(0.001, 1000))
    km_bis = parameter(1 * U, within=(0.001, 1000))
    glycolysis = cycle(
        rate=turnover * active * bis / (bis + km_bis * (1 + mono / km_mono)),
        per_cycle=[spend(1, bis), form(1, ketone), form(1, phosphorylated)],
        publish_extent=True,
    )
    fructolysis = cycle(
        rate=turnover * active * mono / (mono + km_mono * (1 + bis / km_bis)),
        per_cycle=[spend(1, mono), form(1, ketone), form(1, aldehyde)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_aldob", U)
f1p = cell.stock(cytosol, "fructose_1_phosphate", U)
glyceraldehyde = cell.stock(cytosol, "glyceraldehyde", U)
reaction = AldolaseB(active=active, mono=f1p, bis=fbp, ketone=dhap,
                     aldehyde=glyceraldehyde, phosphorylated=gap)
# Start without a fructose pulse or its aldehyde product.
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, f1p: 0 * U, glyceraldehyde: 0 * U}

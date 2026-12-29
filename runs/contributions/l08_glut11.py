"""GLUT11 Q9BYW1. PMID 11583593 identified expression in heart
and skeletal muscle and fructose-sensitive reconstituted glucose
transport. PMID 17710649 supports fructose passage itself.

Use a muscle surface cohort with intestinal GLUT7 absent. Compare
glucose left for GLUT4 and cytosolic phosphorylation under matched
external glucose with differing fructose. Each sugar transfer preserves
the sum across both sides before metabolic use.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_glut7 import ApicalHexoses
from runs.contributions.l08_trarg1 import glucose, outside
from runs.contributions.l11_glut5 import fructose, outside as external_fructose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MuscleHexoses(ApicalHexoses):
    source = (
        "Borrow the GLUT7 symmetric two-sugar competition law, "
        "0.06 U occupancy scales and 1/T turnover as placeholders. "
        "GLUT11-specific affinities and relative turnover are unknown."
    )


surface = cell.stock(cytosol, "muscle_surface_slc2a11", U)
route = MuscleHexoses(carrier=surface, go=outside, gi=glucose, fo=external_fructose, fi=fructose)
parts: tuple[Component, ...] = (
    route,
    synthesis(surface, 0 * U / T, source="Conditional muscle surface delivery."),
    degradation(surface, 0.1 / T, source="Borrow GLUT7 10 T lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}

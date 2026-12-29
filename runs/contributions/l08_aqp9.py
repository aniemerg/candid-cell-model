"""O43315 RHEA:29675. Conditional hepatic basolateral AQP9.
Human AQP9 in oocytes (doi:10.1152/ajprenal.1999.277.5.F685)
supports both neutral solutes, with urea permeability 30.2 vs
1.5 times 10^-6 cm/s in controls. Use direction only. Surface
area, expression and cell volume are unknown. In the dilute limit
ignore pore competition, swelling and pH effects. No fixed coupling.

Vary one surface cohort after external glycerol and ARG1 pulses.
Compare GK trapping and basolateral urea accumulation. Sum glycerol
across both sides with kinase and lipase extents. Sum urea across
bath and cell against ARG1 production, leaving renal UT-A1 absent.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_arg1 import urea
from runs.contributions.l08_aqp3 import GlycerolPore, outside, glycerol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Aqp9Passage(GlycerolPore):
    source = (
        "Assume equal reference volumes, four independent pores per tetramer. "
        "Use the AQP3 glycerol and UT-A1 urea scales, both 0.5/(U T). "
        "Allow shared cytosolic urea access at 2/T as for glycerol."
    )


surface = cell.stock(cytosol, "basolateral_aqp9_pores", U)
external = cell.stock(cytosol, "basolateral_urea", U)
parts: tuple[Component, ...] = (
    Aqp9Passage(pore=surface, external=outside, internal=glycerol).named("aqp9_glycerol"),
    Aqp9Passage(pore=surface, external=external, internal=urea).named("aqp9_urea"),
    Access(pool=urea).named("free_urea_access"),
    synthesis(surface, 0 * U / T, source="Optional delivery in protomer equivalents."),
    degradation(surface, 0.1 / T, source="Borrow AQP3 10 T surface residence."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, external: 0 * U}

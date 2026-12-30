"""Extracellular glycerol 3-phosphate, separate from cytosolic GPD1.

RHEA:16061 and 15017. GDPD5 can supply this extracellular monoester
to ALPI in a compatible expression scenario. No initial input assumed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


g3p = cell.stock(cytosol, "outside_glycerol_3_phosphate", U)
parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {g3p: 0 * U}

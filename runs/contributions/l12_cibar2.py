"""Conditional multiciliated epithelium. PMID 27528616 supports FAM92B
binding Chibby and membrane remodeling. PMC4195830 links Chibby to
CEP164 and Rabin8-dependent vesicle recruitment in airway epithelium.
Hypothesis for human CIBAR2: the bound pair can support docking.

Use finite ciliary Chibby distinct from nuclear phospho-CBY1. Compare
1 U ciliary CBY1 with 0 or 1 U CIBAR2 at equal loaded carrier supply.
Follow basal Rabin8 and available CEP164 sites. Count each protein in
free, pair and tether states and one site and loaded carrier per tether.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l12_trappc14 import PreciliaryTether
from runs.contributions.l11_cep164 import loaded, rab, basal, assembled, docked
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChibbyBinding(BAF45Binding):
    source = "Assume one BAR binding unit per Chibby, 1/(U T) association and 2 T residence."


class ChibbyDocking(PreciliaryTether):
    source = (
        "Borrow l12_trappc14 encounter 1/(U² T), escape 0.5/T and docking "
        "1/T to isolate alternative site occupancy. Assume one pair per "
        "contact and immediate recycling after docking. No TRAPPII in this state."
    )


cby = cell.stock(cytosol, "ciliary_chibby", U)
bar = cell.stock(cytosol, "cibar2_binding_units", U)
pair = cell.stock(cytosol, "cby1_cibar2", U)
contact = cell.stock(cytosol, "cby1_cibar2_rabin8_cep164_contact", U)
parts: tuple[Component, ...] = (
    ChibbyBinding(scaffold=cby, partner=bar, assembled=pair),
    ChibbyDocking(complex_=pair, carrier=loaded, site=assembled, tether=contact,
                   attached=docked, targeting=rab, delivered=basal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cby, bar, pair, contact)}

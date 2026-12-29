"""VPS11 allocation upstream of HOPS-mediated ADRB2 delivery.

Q96JC1, Q9H270, PMID 25266290 support the alternative human HOPS
and CORVET subunits. BioGRID interaction 3375066 supports VPS39
association with VPS11. Infer mutually exclusive early capture from
yeast domain mapping (doi:10.1111/j.1600-0854.2010.01097.x). The
VPS3 contact represents a reversible precursor only. It withholds
released TGFBRAP1 from SMAD4 and VPS8 while occupied.

In a finite assembly pulse supply VPS11 and VPS3 alongside VPS16,
VPS18, VPS41 and VPS33A. Vary VPS39 with the initial pair empty.
Count VPS11 once in either pair or downstream HOPS state. As VPS39
captures VPS11, l09_vps33a can move docked ADRB2 into the lumen,
and more VPS3 remains available for beta1 integrin recycling.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_tgfbrap1 import vps3
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps16 import pair
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetherChoice(BAF45Binding):
    source = (
        "Assume one arm per VPS11, matching l09_vps33a contact rates "
        "of 1/(U T) and 0.5/T for both choices in absence of relative "
        "affinities. Ignore subunit replacement during assembly."
    )


vps11 = cell.stock(cytosol, "free_vps11", U)
vps39 = cell.stock(cytosol, "free_vps39", U)
early = cell.stock(cytosol, "vps11_tgfbrap1", U)
parts: tuple[Component, ...] = (
    TetherChoice(scaffold=vps11, partner=vps39, assembled=pair).named("vps39_capture"),
    TetherChoice(scaffold=vps11, partner=vps3, assembled=early).named("vps3_capture"),
    Access(pool=vps11).named("vps11_access"),
    Access(pool=pair).named("vps11_vps39_access"),
)
start: dict[Stock, Quantity] = {vps11: 0 * U, vps39: 0 * U, early: 0 * U}

"""PMID 12493742 reports betaglycan-facilitated competition.
Treat positive association with ACVR2A as increased occupancy.
Use mature extracellular inhibin A (alpha:beta-A) on a recipient
cell. Keep the gonadal inhibin B production pulse separate.
Assume one complex on either ACVR2A chain excludes a signaling
dimer from that pair, as for inhibin B with TGFBR3L.

At matched TGFBR3 mRNA and inhibin A vary let-7a. Compare
activin A capture and ALK4-dependent SMAD2 marks. Each occupied
betaglycan retains both ligand chains. Only the blocked form
additionally holds two ACVR2A chains, with no priming debit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tgfbr3l import InhibinContact, Access, two
from runs.contributions.l06_tgfbr3 import golgi, coat
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


ligand, surface, occupied, blocked = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_inhibin_a", "surface_betaglycan", "tgfbr3_inhibin_a", "tgfbr3_inhibin_a_actriia_pair",
))
parts: tuple[Component, ...] = (
    coat.SurfaceDelivery(arrived=golgi, exposed=surface).named("tgfbr3_surface"),
    # Assume inhibin B reference encounters and dwell, no inferred affinity rank.
    InhibinContact(receptor=surface, matrix=ligand, bound=occupied).named("inhibin_a_capture"),
    InhibinContact(receptor=occupied, matrix=two, bound=blocked).named("inhibin_a_exclusion"),
    Access(pool=occupied).named("inhibin_a_contact_access"),
    Access(pool=surface).named("surface_betaglycan_access"),
    degradation(surface, 0.1/T, source="Borrow free ACVR2A lifetime at the surface."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

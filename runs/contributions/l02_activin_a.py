"""INHBA homodimer. PMID 26047946 reports ACVR2 competition
between activin A and BMPs and supports canonical ALK4 signaling.
Transfer the receptor competition only to a permissive human
cohort. Share the ActRIIA pair from activin B with both BMP routes.
Use the ALK4 pair accessible to myostatin. No alpha subunit,
precursor processing or alternative type II partner in this pulse.

Vary mature activin A at matched BMP7 and compare SMAD2 and SMAD5
marking. Count two beta-A chains plus one ACVR2A pair from capture,
one ALK4 pair from recruitment, two effective activation phosphates
per primed assembly and two per downstream SMAD2.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_acvr1c import ActivinBAssembly, two
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mstn import AlkFourSignal, one, smad2, dual, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivinAAssembly(ActivinBAssembly):
    source = "Assume ordered stable assembly with type II first and 1 T unit encounters as for activin B."


ligand, captured, poised, active = states = tuple(cell.stock(cytosol, name, U) for name in (
    "external_activin_a", "activin_a_actriia", "activin_a_actriia_alk4", "activin_a_actriia_alk4_p",
))
parts: tuple[Component, ...] = (
    Access(pool=one).named("alk4_pair_access"),
    ActivinAAssembly(ligand=ligand, second=two, first=one, captured=captured, poised=poised),
    AlkFourSignal(poised=poised, active=active, substrate=smad2, product=dual,
                  donor=atp_c, spent=adp_c).named("activin_a_signal"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

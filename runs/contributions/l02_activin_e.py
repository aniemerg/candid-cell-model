"""P58166, PMC10557571. Activin E signals through ALK7 using
ActRIIA or ActRIIB. Test a receiving cell with mature extracellular
beta-E homodimer. Select the SMAD2 branch. No hepatic expression
or long-distance delivery inferred from the adipocyte response.

At fixed ALK7 and activin E vary free ActRIIB. Compare ACVR2A
remaining for activin B and total SMAD2 transfer. Keep the bound
type II pairs distinct, each carrying one ligand and eventually
one ALK7 pair. Two ATP per receptor activation and per SMAD2.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_activin_c import ActivinCRecruitment, AlkSevenSignal, two, one, smad2, dual, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mstn import two as alternative
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivinERecruitment(ActivinCRecruitment):
    source = "Match activin C capture and 1 T escape for either receptor. No assigned preference."


ligand = cell.stock(cytosol, "external_activin_e", U)
parts: tuple[Component, ...] = (Access(pool=ligand).named("activin_e_access"),)
start: dict[Stock, Quantity] = {ligand: 0 * U}
for label, receptor in (("actriia", two), ("actriib", alternative)):
    prefix = "activin_e_" + label
    captured, poised, active = states = tuple(cell.stock(cytosol, prefix + suffix, U)
                                              for suffix in ("", "_alk7", "_alk7_p"))
    parts += (
        SkaPairing(first=ligand, second=receptor, pair=captured, off=1/T).named(prefix + "_capture"),
        Access(pool=captured).named(prefix + "_access"),
        ActivinERecruitment(captured=captured, kinase=one, poised=poised).named(prefix + "_recruit"),
        AlkSevenSignal(poised=poised, active=active, substrate=smad2, product=dual,
                       donor=atp_c, spent=adp_c).named(prefix + "_signal"),
    )
    start.update({s: 0 * U for s in states})

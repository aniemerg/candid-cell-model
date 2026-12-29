"""Dock PBRM1 and a transferable SMARCA4 module on a PBAF core.

R-HSA-9933237, PMID 30343899 and 26601204. Choose SMARCA4 with
ACTB and ACTL6A already present in GBAF, distinct from the ACTL6B
exchange in l07_pbaf. Assume SS18 and other displaced partners are
held for return to GBAF as in esBAF motor exchange. Count PBRM1
once per motor and PHF10 once per ARID2-BRD7 scaffold.

The motor intermediate cannot open chromatin until docking. PHF10
competition with esBAF and npBAF can therefore change ATP-dependent
opening even at fixed total SMARCA4. No extra active motor supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_esbaf_arid import scaffold as common
from runs.contributions.l07_nbaf import NeuronalOpening
from runs.contributions.l07_npbaf import free_phf10
from runs.contributions.l07_pbaf import RemodelerAccess, gbaf
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class PolybromoDocking(BAF45Binding):
    source = "R-HSA-9933237. Borrow 1/(U T) binding and 2 T residence from esBAF motor exchange."


class PolybromoOpening(NeuronalOpening):
    source = "Borrow net opening at 0.4/(U² T) and one ATP per effective transition from ACTL6B PBAF."


pbrm1, motor, scaffold, core, active = (cell.stock(nucleus, key, U) for key in (
    "free_pbrm1", "smarca4_actl6a_pbrm1_module", "arid2_brd7_smarcc_core",
    "arid2_brd7_phf10_core", "active_pbrm1_actl6a_pbaf",
))
parts: tuple[Component, ...] = (
    PolybromoDocking(scaffold=gbaf, partner=pbrm1, assembled=motor).named("pbrm1_motor_exchange"),
    PolybromoDocking(scaffold=scaffold, partner=free_phf10, assembled=core).named("pbaf_phf10_capture"),
    PolybromoDocking(scaffold=core, partner=motor, assembled=active).named("pbrm1_docking"),
    PolybromoOpening(enzyme=active, closed=ac.closed, opened=ac.opened,
                     atp=atp_c, adp=adp_c, phosphate=phosphate_c),
    *(RemodelerAccess(pool=s).named("pbrm_access_" + s.key.replace(".", "_")) for s in (pbrm1, motor, core)),
    synthesis(pbrm1, 0 * U / T, source="Optional PBRM1 pulse."),
    degradation(pbrm1, 0.05 / T, source="Borrow GBAF 20 T lifetime without converting hepatocyte hours."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pbrm1, motor, scaffold, core, active)}

# R-HSA-9932843. PMID 30343899 supports ARID2 commitment of the
# common core. Select SMARCD1 on the SMARCC1-SMARCC2 heterodimer.
# Assume BRD7 binds after ARID2 and before PHF10. The earlier scaffold
# pulse remains an alternative starting form. Count one common core
# in every state from ARID2 capture through productive motor docking.
# The shared access rule in l07_np_precursor also covers this route.
arid2 = cell.stock(nucleus, "free_arid2", U)
brd7 = cell.stock(nucleus, "free_brd7", U)
committed = cell.stock(nucleus, "arid2_smarcc_core", U)
start.update({arid2: 0 * U, brd7: 0 * U, committed: 0 * U})
parts += (
    PolybromoDocking(scaffold=common, partner=arid2, assembled=committed).named("pbaf_arid2"),
    PolybromoDocking(scaffold=committed, partner=brd7, assembled=scaffold).named("pbaf_brd7"),
    RemodelerAccess(pool=committed).named("arid2_core_access"),
    RemodelerAccess(pool=scaffold).named("arid2_brd7_access"),
)

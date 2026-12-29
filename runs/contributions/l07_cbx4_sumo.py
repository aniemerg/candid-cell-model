"""SUMO1 limits HDAC recruitment by the H3K36me2 reader DNMT3A.

R-HSA-4655440, PMID 17439403 (cellular coexpression) supports CBX4
E3 activity. PMID 14752048 reports loss of HDAC1/2 interaction.
Select HDAC1. Assume unchanged K36me2 docking for tagged DNMT3A,
without assigning changed DNA methylation activity. Only untagged
docked molecules can retain an HDAC partner. HDAC must leave before
the reader releases its dock. No additional histone chemistry inferred.

Compare a 1 U me2 pulse with 0.5 U available HDAC1 and variable free
CBX4 at fixed charged UBC9. Count occupied slots in both reader forms
and HDAC complexes. One SUMO per modified free or docked molecule,
retained over the pulse. CBX4 in PRC1 is unavailable for transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l07_kdm4a as k36
from runs.contributions.l07_canonical import cbx4
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.contributions.l10_pias1 import ReceptorLicensing
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class DNMT3ATransfer(ReceptorLicensing):
    source = "R-HSA-4655440. Borrow PIAS1 1/(U² T) transfer from charged UBC9 to free reader."


class ModifiedReader(k36.K36Recruitment):
    source = "PMID 17439403. Match unmodified docking in absence of measured affinity change."


class HDACCapture(BAF45Binding):
    source = "PMID 14752048. Assume one HDAC1 per reader, 1/(U T) capture and 2 T residence."


tagged = cell.stock(nucleus, "sumo1_dnmt3a", U)
docked = cell.stock(nucleus, "sumo1_dnmt3a_recruited", U)
hdac = cell.stock(nucleus, "free_hdac1", U)
held = cell.stock(nucleus, "dnmt3a_recruited_hdac1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, docked, hdac, held)}
parts: tuple[Component, ...] = (
    synthesis(cbx4, 0 * U / T, source="Optional CBX4 supply, preserving the closed baseline input."),
    degradation(cbx4, 0.05 / T, source="Assume 20 T mean free lifetime, protected in PRC1."),
    RemodelerAccess(pool=k36.a).named("dnmt3a_access"),
    RemodelerAccess(pool=k36.bound_a).named("dnmt3a_dock_access"),
    DNMT3ATransfer(ligase=cbx4, precursor=k36.a, productive=tagged, loaded=charged, spent=free),
    ModifiedReader(signal=k36.me2, free=tagged, docks=k36.docks, recruited=docked),
    HDACCapture(scaffold=k36.bound_a, partner=hdac, assembled=held),
)

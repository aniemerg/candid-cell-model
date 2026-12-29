"""Q96S42. At matched external NODAL dimer and surface CRIPTO vary
secreted LEFTY and compare NODAL captured by the CRIPTO and CFC1
receptor assemblies, SMAD2 double phosphorylation and the CRIPTO
left for LRP6. LEFTY removes NODAL signaling in two ways: it holds
the NODAL dimer away from the receptor assembly, and it holds the
CRIPTO coreceptor. Each held unit is one LEFTY with one NODAL dimer
or one CRIPTO, all returned intact on release. Embryonic or
pluripotent cell context, conditional on the LEFTY supply.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_nodal import ligand
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_cripto import free as cripto
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeftyHold(TransContact):
    source = (
        "PMID 15150278 (Chen and Shen 2004, transfected cells and "
        "embryo assays with mouse proteins) Lefty binds Nodal and "
        "blocks its receptor complex, and separately binds the "
        "EGF-CFC coreceptors. Reactome R-HSA-1181150 places both in "
        "human NODAL signaling. No affinity or stoichiometry is "
        "reported. Assumed: one LEFTY per NODAL dimer unit or per "
        "CRIPTO, 1/(U T) capture and 2 T residence from the borrowed "
        "contact class, the same for both targets. LEFTY1 and LEFTY2 "
        "are pooled. Only free ligand and free CRIPTO are captured. "
        "CFC1 is the other EGF-CFC target and is not coupled yet."
    )


# Owned here: secreted LEFTY and its two held forms. The NODAL dimer and
# CRIPTO keep their owners and policies (external_nodal_access in
# l06_cfc1, nodal_cripto_access in l02_nodal).
lefty = cell.stock(cytosol, "secreted_lefty", U)
with_nodal = cell.stock(cytosol, "lefty_nodal_dimer", U)
with_cripto = cell.stock(cytosol, "lefty_surface_cripto", U)
parts: tuple[Component, ...] = (
    LeftyHold(receptor=lefty, sites=ligand, occupied=with_nodal).named("l06_lefty_nodal_hold"),
    LeftyHold(receptor=lefty, sites=cripto, occupied=with_cripto).named("l06_lefty_cripto_hold"),
    Access(pool=lefty).named("l06_lefty_free_access"),
    synthesis(lefty, 0 * U / T, source="Optional LEFTY secretion. No Translation makes it yet."),
    degradation(lefty, 0.05 / T, source="Assume 20 T extracellular lifetime. Held forms protected."),
)
start: dict[Stock, Quantity] = {lefty: 0 * U, with_nodal: 0 * U, with_cripto: 0 * U}

"""P07327 135247 (cytosol IDA) and GO:0004745 (IBA).

Human ADH assays, PMID 9705855, support access to free retinol,
including for class I alpha-alpha. Despite the carrier in the GO term,
require release from RBP1 before oxidation. Compare an optional active
homodimer cohort against concurrent LRAT and HSD17B13 use. Count one
retinal and NADH per turnover. Ignore reversal, protons and other alcohols.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l08_hsd17b13 import RetinolOxidation, retinal
from runs.contributions.l11_rbp1 import retinol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CytosolicRetinol(RetinolOxidation):
    source = (
        "P07327, PMID 9705855. Borrow the l08_hsd17b13 low-substrate "
        "rate of 0.25/T at unit enzyme and NAD for parity only."
    )


active = cell.stock(cytosol, "active_adh1a_dimer", U)
route = CytosolicRetinol(enzyme=active, alcohol=retinol, aldehyde=retinal, oxidized=nad, reduced=nadh)
supply = synthesis(active, 0 * U / T, source="Optional active dimer pulse, no background addition.")
loss = degradation(active, 0.1 / T, source="Assume same 10 T lifetime as adjacent oxidation route.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}

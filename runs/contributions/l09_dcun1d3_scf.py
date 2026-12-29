"""R-HSA-8956200. PMID 25349211 supports myristoylation-dependent
cullin retention by DCUN1D3. Select FBXL14 from the Reactome
alternatives. Represent the cytosolic face with l09_dcun1d3.local.
Compare CCC engagement, CAND1 exchange and UBE2M positioning with
matched SCF supply. Held material counts once each toward DCUN1D3,
CUL1, RBX1, SKP1 and FBXL14 inventories. No new turnover source.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_cand1_cyt import CulOneContact, scaffold
from runs.contributions.l09_dcun1d3 import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MembraneScfRetention(CulOneContact):
    source = (
        "Assume membrane capture at 1/(U T) and return at 0.5/T "
        "as for CAND1 binary contacts. Treat captured SCF as "
        "inaccessible to soluble cofactors and DCUN1D3 as occupied "
        "for CUL3 delivery. This coarse exclusion tests competition "
        "without assigning a direct DCUN1D2 inhibitory interaction."
    )


held = cell.stock(cytosol, "myr_dcun1d3_scf_fbxl14", U)
parts: tuple[Component, ...] = (
    MembraneScfRetention(inhibitor=local, partner=scaffold, bound=held),
)
start: dict[Stock, Quantity] = {held: 0 * U}

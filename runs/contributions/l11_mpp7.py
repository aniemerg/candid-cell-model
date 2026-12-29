"""At equal CASK-Mint cores and MPP7 compare LIN7B tracer retention
with LIN7A-dependent Kir2.3 internalization as DLG1 arrives. Count a
single MPP7 and LIN7 per dimer or trimer. Only the junctional trimer
retains DLG1. Preserve the short closed LIN7 supply.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l08_lin7a import lin as a
from runs.contributions.l08_lin7b import lin as b
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MppContact(InhibitorBinding):
    source = (
        "Q9HAP6 PMID 17237226 MPP7 dimerizes with all LIN7 forms "
        "but the DLG1 trimer was reported with LIN7A or C. Select "
        "A only for 1:1:1 assembly, keeping the B dimer separate. "
        "Assume L27 site competition with CASK and rapid junctional "
        "recruitment upon DLG1 binding. Use 1 T unit encounters and "
        "2 T residence, with free partner turnover only."
    )


mpp, dlg, pair_a, pair_b, junction = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mobile_mpp7", "mobile_dlg1", "mpp7_lin7a", "mpp7_lin7b", "junction_dlg1_mpp7_lin7a",
    )
)
parts: tuple[Component, ...] = (
    MppContact(inhibitor=mpp, partner=a, bound=pair_a).named("mpp7_bind_lin7a"),
    MppContact(inhibitor=mpp, partner=b, bound=pair_b).named("mpp7_bind_lin7b"),
    MppContact(inhibitor=pair_a, partner=dlg, bound=junction).named("mpp7_junction"),
    Access(pool=a).named("lin7a_access"),
    Access(pool=b).named("lin7b_access"),
    Access(pool=pair_a).named("mpp7_lin7a_access"),
    *(part for protein, name in ((mpp, "mpp7"), (dlg, "dlg1")) for part in (
        Access(pool=protein).named(name + "_access"),
        synthesis(protein, 0 * U / T, source="Optional unassembled epithelial partner supply."),
        degradation(protein, 0.1 / T, source="Assume five binding intervals per free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

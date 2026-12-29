"""CPX-6308, ECO:0000353, active 1:1 ATP10B-CDC50A on lysosomal membrane.

doi:10.1007/s00401-020-02145-7: fluorescent lipid translocation in
isolated membrane fractions and greater ATPase stimulation with mixed
PC and GlcCer than either alone at the same total lipid concentration.
Use positive cross-stimulation rather than mutually exclusive substrates.
Its magnitude and conversion to net lipid movement are assumptions.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LeafletTransfer(Component):
    source = (
        "Count one lipid per ATP hydrolyzed, ADP returned, phosphate implicit. "
        "Assume linear response over the 0–1 U pulse. Per U complex at 1 U "
        "ATP choose one quarter of the reference pump rate per lipid U. "
        "Half a unit of partner lipid raises demand by 25 percent. "
        "No synthesis, passive return or degradation of pulse lipids."
    )
    active: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(0.15 / (U * U * T), nonnegative=True)
    gain = parameter(0.5 / U, nonnegative=True)
    flip = cycle(
        rate=turnover * active * inner * atp * (1 + gain * partner),
        per_cycle=[move(1, inner, outer), move(1, atp, adp)], publish_extent=True,
    )


# Both leaflets belong to the lysosome. Outer denotes the cytosolic face.
active = cell.stock(lysosome, "atp10b_cdc50a", U)
glc_in = cell.stock(lysosome, "glccer_lumen_leaflet", U)
glc_out = cell.stock(lysosome, "glccer_cytosol_leaflet", U)
pc_in = cell.stock(lysosome, "pc_lumen_leaflet", U)
pc_out = cell.stock(lysosome, "pc_cytosol_leaflet", U)
glc = LeafletTransfer(active=active, inner=glc_in, outer=glc_out, partner=pc_in,
                      atp=atp_c, adp=adp_c).named("atp10b_glccer")
pc = LeafletTransfer(active=active, inner=pc_in, outer=pc_out, partner=glc_in,
                     atp=atp_c, adp=adp_c).named("atp10b_pc")
supply = synthesis(active, 0.02 * U / T, source="Assume assembly and arrival balance loss at 1 U.")
loss = degradation(active, 0.02 / T, source="Assume 50 T mean lifetime, slow against lipid redistribution.")
parts: tuple[Component, ...] = (glc, pc, supply, loss)
# Equal illustrative tracer loads. Compare with 1 U of either alone.
start: dict[Stock, Quantity] = {
    active: 1 * U, glc_in: 0.5 * U, pc_in: 0.5 * U, glc_out: 0 * U, pc_out: 0 * U,
}

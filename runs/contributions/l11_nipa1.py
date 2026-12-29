"""At fixed total carrier pulse vary the fraction supplied as NIPA1.

Compare SLC41A1 and TRPM6 fluxes. Count each carrier across both
locations and Mg across extracellular, cytosolic and matrix stocks.
Hold the membrane driving force inward, excluding alternate permeants.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_slc41a1 import mg_in, mg_out
from runs.contributions.l11_nipa2 import MagnesiumRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NipaOne(MagnesiumRecruitment):
    source = (
        "Q7RTP0 RHEA:29827. PMID 17166836 Xenopus oocyte uptake Km "
        "0.69 ± 0.21 mM and low-Mg surface recruitment. Use 1 mM/U "
        "external Mg as in NIPA2. Match its 0.05/T saturated turnover, "
        "1 U recruitment midpoint and 2 T surface residence to isolate "
        "affinity differences. Assume fixed supply over trafficking "
        "timescale, omitting slower changes to expression."
    )


endosome = cell.stock(cytosol, "early_endosome_nipa1", U)
surface = cell.stock(cytosol, "surface_nipa1", U)
parts: tuple[Component, ...] = (
    NipaOne(endosome=endosome, surface=surface, outside=mg_out, inside=mg_in, half=0.69 * U),
    synthesis(endosome, 0 * U / T, source="Optional NIPA1 cohort."),
    degradation(endosome, 0.05 / T, source="Borrow NIPA2 20 T endosomal lifetime."),
)
start: dict[Stock, Quantity] = {endosome: 0 * U, surface: 0 * U}

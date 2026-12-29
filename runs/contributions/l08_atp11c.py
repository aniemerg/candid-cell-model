"""MAR11613. PMID 25315773, human plasma membrane flippases in
cell assays, supports inward ATP11C transport of PE and PS.
Follow outer-to-inner movement. Keep PE at headgroup resolution
since the C12-specific selectivity and even the acyl description
in GEM are uncertain. Conditional preassembled ATP11C-CDC50A.

Compare ATP11A PE uptake and PS available for ORP6 at matched
outer lipids with and without this additional surface cohort.
Conserve each lipid across both leaflets before ORP transport
and count one ATP per flip, with buffered water and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l11_atp11a as membrane
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Atp11cFlip(membrane.AminophospholipidFlip):
    source = (
        "PMC4705396, assume permissive calcium. Borrow ATP11A "
        "1 U substrate midpoints and 1/T maximal rate at 1 U ATP "
        "as a matched capacity comparison, without a chain preference."
    )


active = cell.stock(cytosol, "surface_atp11c_cdc50a", U)
parts: tuple[Component, ...] = (
    Atp11cFlip(carrier=active, outer_pe=membrane.outer_pe, inner_pe=membrane.inner_pe,
               outer_ps=membrane.outer_ps, inner_ps=membrane.pm_ps, atp=membrane.atp_c,
               adp=membrane.adp_c, pi=membrane.phosphate_c),
    Access(pool=membrane.outer_pe).named("outer_pe_access"),
    synthesis(active, 0 * U / T, source="Optional surface pulse with assembly implicit."),
    degradation(active, 0.1 / T, source="Borrow ATP11A 10 T active residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

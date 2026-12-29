"""Conditional membrane-associated LIPI isoform 1.
Vary arrival at fixed external PA and follow competing LIPH cleavage,
LPAR6 recruitment and external palmitate available to FABP1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_liph import OuterLipase, bath, lpa, pa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LipiCleavage(OuterLipase):
    source = (
        "Q6XZB0 isoform 1, PMID 12963729 phosphatidate-selective PLA1, "
        "RHEA:40943. Use the same 16:0/18:1 outer leaflet substrate "
        "and 2-oleoyl LPA tracer as LIPH. Borrow 1/T turnover and 1 U "
        "half-saturation as a matched comparison. Buffer water and H+, "
        "neglect acyl migration and omit soluble enzyme."
    )


active = cell.stock(cytosol, "surface_lipi_isoform_1", U)
parts: tuple[Component, ...] = (
    Access(pool=pa).named("outside_palmitoyl_oleoyl_pa_access"),
    LipiCleavage(enzyme=active, pa=pa, ligand=lpa, acid=bath),
    synthesis(active, 0 * U/T, source="Optional delivery only in a LIPI-expressing context."),
    degradation(active, 0.05/T, source="Borrow LIPH 20 T mean surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

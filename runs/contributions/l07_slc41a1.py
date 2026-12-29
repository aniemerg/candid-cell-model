"""Conditional electroneutral Mg exchange across the l10_nak interface.

Start with a twofold intracellular Mg excess. Compare equal sodium with
more sodium outside at fixed total Na. Forward exchange restores pump
substrate. Each ion's two-sided sum is invariant under both exchange
directions. Equal effective volumes and ideal activities as in l10_nak.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MagnesiumExchange(Component):
    source = (
        "R03 Q8IVJ1 GO:0061768. PMID 22031603 observed ~91% less Mg "
        "efflux on Na replacement in HEK293. PMID 30417250 instead found "
        "Na-independent Mg extrusion by isotope assay in HEK293. Model only "
        "the Na-coupled hypothesis. Assume two Na per Mg for neutrality, "
        "symmetric dilute mass action giving 0.05 U/T each way at 1 U "
        "carrier, 1 U Mg and 3 U Na per side. No binding or buffering."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    mi: Stock = reads_amount(U)
    mo: Stock = reads_amount(U)
    k = parameter((0.05 / 9) / (U * U * U * T), nonnegative=True)
    export = cycle(
        rate=k * carrier * mi * no * no,
        per_cycle=[spend(1, mi), form(1, mo), spend(2, no), form(2, ni)],
        publish_extent=True,
    )
    uptake = cycle(
        rate=k * carrier * mo * ni * ni,
        per_cycle=[spend(1, mo), form(1, mi), spend(2, ni), form(2, no)],
        publish_extent=True,
    )


mg_in = cell.stock(cytosol, "free_magnesium", U)
mg_out = cell.stock(cytosol, "free_magnesium_outside", U)
surface = cell.stock(cytosol, "surface_slc41a1", U)
parts: tuple[Component, ...] = (
    # Export here and the NMNAT2 cofactor loading of l11b_nmnat2_magnesium
    # both draw on cytosolic free magnesium.
    Access(pool=mg_in).named("free_magnesium_access"),
    MagnesiumExchange(carrier=surface, ni=sodium_in, no=sodium_out, mi=mg_in, mo=mg_out),
    synthesis(surface, 0.05 * U / T, source="Assume combined translation and insertion."),
    degradation(surface, 0.05 / T, source="Assume 20 T mean active residence."),
)
start: dict[Stock, Quantity] = {mg_in: 2 * U, mg_out: 1 * U, surface: 1 * U}

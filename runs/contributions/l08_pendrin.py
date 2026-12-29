"""O43511. PMID 14715652 polarized MDCK cells expressing NIS and
pendrin support basolateral uptake followed by apical iodide exit.
Resolve the follicular aliquot separately from the NIS bath. Model
electroneutral Cl/I exchange only, omitting bicarbonate competition
and organification. No tissue secretion rate inferred.

In an optional thyroid pulse vary surface pendrin at fixed PAX8
drive and basolateral iodide. CLN7 competes for cytosolic iodide.
Sum basolateral, cytosolic, lysosomal and apical iodide, accounting
separately for any iodide released from organic substrates.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_slc6a14 import chloride_in
from runs.contributions.l08_cln7 import iodide
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PendrinExchange(Component):
    source = (
        "Assume equal effective volumes and symmetric 1:1 dilute exchange. "
        "Set the initial efflux coefficient at 3 U apical Cl and 1 U "
        "carrier to 0.45/T, matching the illustrative NIS uptake scale."
    )
    transporter: Stock = reads_amount(U)
    cyt_i: Stock = reads_amount(U)
    cyt_cl: Stock = reads_amount(U)
    apical_i: Stock = reads_amount(U)
    apical_cl: Stock = reads_amount(U)
    activity = parameter(0.15 / (U * U * T), nonnegative=True)
    secrete = cycle(rate=activity * transporter * cyt_i * apical_cl,
                    per_cycle=[move(1, cyt_i, apical_i), move(1, apical_cl, cyt_cl)],
                    publish_extent=True)
    reverse = cycle(rate=activity * transporter * apical_i * cyt_cl,
                    per_cycle=[move(1, apical_i, cyt_i), move(1, cyt_cl, apical_cl)],
                    publish_extent=True)


active = cell.stock(cytosol, "apical_pendrin", U)
lumen_i = cell.stock(cytosol, "follicular_iodide", U)
lumen_cl = cell.stock(cytosol, "follicular_chloride", U)
route = PendrinExchange(transporter=active, cyt_i=iodide, cyt_cl=chloride_in,
                        apical_i=lumen_i, apical_cl=lumen_cl)
parts: tuple[Component, ...] = (
    route, Access(pool=iodide).named("cytosolic_iodide_access"),
    synthesis(active, 0 * U / T, source="Optional thyroid surface cohort."),
    degradation(active, 0.1 / T, source="Assume a 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lumen_i: 0 * U, lumen_cl: 3 * U}

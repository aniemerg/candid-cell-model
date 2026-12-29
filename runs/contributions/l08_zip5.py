"""Q6ZMH5 RHEA:29351. Optional basolateral epithelial ZIP5.
PMID 15358787 reports removal of mouse ZIP5 from the surface during
zinc deficiency. Transfer direction only, using falling bath zinc as a
proxy for zinc status. Niu et al. PMID 35579278 EV2 Tab3 row 6633,
12500 total copies per primary human hepatocyte, cannot fix the active
enterocyte fraction, ploidy adjustment or copies/U. No inferred dose.

Compare lysosomal zinc capture after equal basolateral zinc pulses
with and without ZIP5 withdrawal. Use ZIP4's finite bath as serosal,
leaving apical ZIP4 absent. Count mobile, bound and stored zinc with
bath zinc. Count both ZIP5 forms plus turnover. No return during pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zip2 import SurfaceZipTwo, outside, mobile
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZipFive(SurfaceZipTwo):
    source = (
        "Use ZIP2 saturable uptake at fixed membrane drive as a proxy. "
        "Borrow ZIP4 withdrawal midpoint and 2 T wait at half occupancy "
        "with reversed zinc dependence. Use 2/T surface access."
    )
    internal: Stock = reads_amount(U)
    half = parameter(0.25 * U, within=(0.001, 1000))
    removal = parameter(1 / T, nonnegative=True)
    retrieve = flow(source=SurfaceZipTwo.surface, target=internal,
                    rate=removal * SurfaceZipTwo.surface * half / (half + SurfaceZipTwo.bath),
                    publish_total=True)


surface = cell.stock(cytosol, "basolateral_zip5", U)
internal = cell.stock(cytosol, "withdrawn_zip5", U)
parts: tuple[Component, ...] = (
    ZipFive(surface=surface, bath=outside, mobile=mobile, internal=internal),
    Access(pool=surface).named("zip5_surface_access"),
    synthesis(surface, 0 * U / T, source="Optional mature basolateral cohort."),
    *(degradation(s, 0.1 / T, source="Assume ZIP2 10 T mean lifetime.") for s in (surface, internal)),
)
start: dict[Stock, Quantity] = {surface: 0 * U, internal: 0 * U}

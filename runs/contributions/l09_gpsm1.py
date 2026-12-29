"""Q86YR5. PMID 10969064, AGS3 GPR binding and nucleotide
retention assays. Count accessible GPR sites on GPSM1, up to
four per full-length molecule, without assuming complete exposure.
Only GDP-loaded free alpha enters this reservoir. Compare GPR88
and ADORA1 exchange at matched beta-gamma and GTP. Each occupied
site retains one GDP until alpha release, without consuming GTP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gpr88 import alpha as one
from runs.contributions.l08_gnai2 import alpha as two
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdiCapture(Component):
    source = (
        "Assume independent sites with equal affinity for both alpha "
        "isoforms. Match beta-gamma encounter at 1/(U T) and 4 T "
        "residence to isolate finite site competition."
    )
    site: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=binding * site * alpha,
                    per_cycle=[move(1, alpha, held), spend(1, site)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, alpha), form(1, site)])


sites = cell.stock(cytosol, "available_gpsm1_gpr_sites", U)
gi1 = cell.stock(cytosol, "gpsm1_gnai1_gdp", U)
gi2 = cell.stock(cytosol, "gpsm1_gnai2_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=sites).named("gpsm1_access"),
    Access(pool=one).named("gnai1_free_access"),
    Access(pool=two).named("gnai2_free_access"),
    GdiCapture(site=sites, alpha=one, held=gi1).named("gpsm1_gi1"),
    GdiCapture(site=sites, alpha=two, held=gi2).named("gpsm1_gi2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, gi1, gi2)}

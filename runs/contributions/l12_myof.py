"""PMID 17702744, endothelial and reconstituted cells. Myoferlin,
dynamin-2 and VEGFR2 form a complex that limits CBL-dependent
ubiquitination. Assume an activated surface cohort and DNM2-dominated
shared dynamin. Keep MYOF stable during this pulse. The hepatocyte
half-life (PMID 29449567) provides no endothelial time conversion.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import marked
from runs.contributions.l09_serpinb13 import loaded
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_spry2 import CblRecognition, active, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceProtection(Component):
    source = (
        "Assume one myoferlin and one GTP-loaded dynamin per receptor, "
        "exclusion from uptake and CBL recognition until release, no "
        "scission or nucleotide turnover during protection. Match CBL "
        "encounter at unit partners and 2 T mean residence. Follow the "
        "tagged receptor to commitment only, retaining its phosphate."
    )
    receptor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * scaffold * receptor * motor,
                 per_cycle=[move(1, receptor, protected), spend(1, scaffold), spend(1, motor)])
    detach = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, receptor), form(1, scaffold), form(1, motor)])


free, protected, engaged, tagged = (
    cell.stock(cytosol, name, U) for name in (
        "surface_myof", "myof_dnm2_gtp_marked_vegfr2", "cbl_marked_vegfr2", "ub_marked_vegfr2",
    )
)
parts: tuple[Component, ...] = (
    SurfaceProtection(receptor=marked, scaffold=free, motor=loaded, protected=protected),
    CblRecognition(free=active, client=marked, complexed=engaged, donor=donor,
                   tagged=tagged).named("cbl_vegfr2"),
    Access(pool=marked).named("marked_vegfr2_access"),
    Access(pool=engaged).named("cbl_vegfr2_access"),
)
# Compare internalized and tagged receptor after a matched recycling
# pulse. Count protected in dynamin, GTP, MYOF and phosphoreceptor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, protected, engaged, tagged)}

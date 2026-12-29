"""Human-GEM 2.2.0 MAR04931. PMID 11417227 human xCT:4F2hc in
oocytes supports 1:1 exchange without sodium. Model a short inward
cystine drive with intact disulfide retained. No reverse mode.

Compare EAAT2 recapture and CTH substrate with and without surface
heterodimers at fixed cystine input. One cystine enters per glutamate
released. Count both species on both sides prior to downstream use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_eaat2 import glutamate, outside as glut_out
from runs.contributions.l11_rbat import inside, outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class XctExchange(Component):
    source = (
        "Match dilute rBAT coefficient 0.5/(U² T), with assumed independent "
        "1 U saturation scales on each face. Share bath cystine at 2/T."
    )
    transporter: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    gi: Stock = reads_amount(U)
    go: Stock = reads_amount(U)
    turnover = parameter(0.5 / T, nonnegative=True)
    cystine_half = parameter(1 * U, within=(0.001, 1000))
    glut_half = parameter(1 * U, within=(0.001, 1000))
    exchange = cycle(
        rate=turnover * transporter * co / (co + cystine_half) * gi / (gi + glut_half),
        per_cycle=[move(1, co, ci), move(1, gi, go)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc7a11_4f2hc", U)
route = XctExchange(transporter=active, ci=inside, co=outside, gi=glutamate, go=glut_out)
parts: tuple[Component, ...] = (
    route, Access(pool=outside).named("external_cystine_access"),
    synthesis(active, 0 * U / T, source="Optional mature heterodimer pulse."),
    degradation(active, 0.1 / T, source="Assume EAAT2 10 T surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

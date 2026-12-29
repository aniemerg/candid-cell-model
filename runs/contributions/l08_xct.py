"""Human-GEM 2.2.0 MAR04931. PMID 11417227 human xCT:4F2hc in
oocytes supports 1:1 exchange without sodium. Model a short inward
cystine drive with intact disulfide retained. No reverse mode.

MAR20217, PMID 35245456 supports xCT-mediated L-kynurenine
import in cultured cells. Restrict to the reconstructed 1:1
glutamate counterflow as a conditional transport assumption.
Compare KYAT1 substrate as bath cystine competes with kynurenine.
Glutamate release equals the sum of both uptake extents.

Compare EAAT2 recapture and CTH substrate with and without surface
heterodimers at fixed cystine input. One cystine enters per glutamate
released. Count both species on both sides prior to downstream use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_afmid import kyn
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
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    # Match the cystine binding scale for sensitivity only.
    kyn_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(0.5 / T, nonnegative=True)
    cystine_half = parameter(1 * U, within=(0.001, 1000))
    glut_half = parameter(1 * U, within=(0.001, 1000))
    _available = turnover * transporter * gi / (gi + glut_half) / (
        1 + co / cystine_half + ko / kyn_half
    )
    import_kyn = cycle(
        rate=_available * ko / kyn_half,
        per_cycle=[move(1, ko, ki), move(1, gi, go)], publish_extent=True,
    )
    exchange = cycle(
        rate=_available * co / cystine_half,
        per_cycle=[move(1, co, ci), move(1, gi, go)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc7a11_4f2hc", U)
kyn_out = cell.stock(cytosol, "kynurenine_outside", U)
route = XctExchange(transporter=active, ci=inside, co=outside, gi=glutamate, go=glut_out,
                    ki=kyn, ko=kyn_out)
parts: tuple[Component, ...] = (
    route, Access(pool=outside).named("external_cystine_access"),
    synthesis(active, 0 * U / T, source="Optional mature heterodimer pulse."),
    degradation(active, 0.1 / T, source="Assume EAAT2 10 T surface residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, kyn_out: 0 * U}

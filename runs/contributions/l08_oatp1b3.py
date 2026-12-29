"""MAR01875. Suga et al., PMC5218478 Table 1, human OATP1B3
in HEK293, CA apparent uptake Km 42.2 µM. Use 1 µM/U as in
l08_oatp1b1. PMID 17412826 supports bidirectional transport and
found no GSH requirement for taurocholate. Omit obligatory GSH
movement here. Retain GEM one bicarbonate counterion as a hypothesis
supported qualitatively by CHO OATP studies (PMID 19129463).

MAR01876 glycocholate. Same study, Km 15.3 µM, Vmax 4.0 pmol/min/mg.
Scale both directions by Vmax relative to CA (21.8 pmol/min/mg).
Compare cholate capture as glycocholate rises. Count each salt separately.

MAR01877 taurocholate. Same study, Km 9.5 µM, Vmax 3.2 pmol/min/mg.
Scale both directions by Vmax relative to CA (21.8 pmol/min/mg).
Compare NTCP sodium uptake after ABCA8 return at equal initial TCA.
Track plasma, cytosolic and canalicular TCA across both uptake routes.

MAR01879 taurochenodeoxycholate. Same study, Km 1.5 µM, Vmax 8.7 pmol/min/mg.
Scale both directions by Vmax relative to CA (21.8 pmol/min/mg).
Compare GCA delivery at low TCDCA input and fixed sodium. Each net
TCDCA uptake via this route returns one bicarbonate to the sinusoid.

Compare BSEP delivery and UGT2A2 use at equal initial sinusoidal
cholate with and without this hepatic cohort. Each net CA entering
leaves one fewer in plasma and adds one bicarbonate outside.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_oatp1b1 import ca_in, cholate, bicarbonate, outside
from runs.contributions.l08_oatp1b1 import gca, gca_in
from runs.contributions.l08_oatp1b1 import tca, tca_in
from runs.contributions.l08_oatp1b1 import tcdca, tcdca_in
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SinusoidalExchange(Component):
    source = (
        "Assume equal volumes and symmetric affinities. Borrow 1/T "
        "turnover and 1 U bicarbonate midpoint from OATP1B1. "
        "No mapping from whole-cell Vmax to carrier count."
    )
    active: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    gcai: Stock = reads_amount(U)
    gcao: Stock = reads_amount(U)
    gca_half = parameter(15.3 * U, within=(0.001, 1000))
    tcai: Stock = reads_amount(U)
    tcao: Stock = reads_amount(U)
    tca_half = parameter(9.5 * U, within=(0.001, 1000))
    tcdcai: Stock = reads_amount(U)
    tcdcao: Stock = reads_amount(U)
    tcdca_half = parameter(1.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(42.2 * U, within=(0.001, 1000))
    base = parameter(1 * U, within=(0.001, 1000))
    _capacity = turnover * active / (1 + gcai / gca_half + tcai / tca_half + tcdcai / tcdca_half + ci / half + bi / base) / (1 + gcao / gca_half + tcao / tca_half + tcdcao / tcdca_half + co / half + bo / base)
    _gca = _capacity * (4.0 / 21.8) / gca_half / base
    gca_entry = cycle(rate=_gca * gcao * bi,
                      per_cycle=[move(1, gcao, gcai), move(1, bi, bo)], publish_extent=True)
    gca_exit = cycle(rate=_gca * gcai * bo,
                     per_cycle=[move(1, gcai, gcao), move(1, bo, bi)], publish_extent=True)
    _tca = _capacity * (3.2 / 21.8) / tca_half / base
    tca_entry = cycle(rate=_tca * tcao * bi,
                      per_cycle=[move(1, tcao, tcai), move(1, bi, bo)], publish_extent=True)
    tca_exit = cycle(rate=_tca * tcai * bo,
                     per_cycle=[move(1, tcai, tcao), move(1, bo, bi)], publish_extent=True)
    _tcdca = _capacity * (8.7 / 21.8) / tcdca_half / base
    tcdca_entry = cycle(rate=_tcdca * tcdcao * bi,
                      per_cycle=[move(1, tcdcao, tcdcai), move(1, bi, bo)], publish_extent=True)
    tcdca_exit = cycle(rate=_tcdca * tcdcai * bo,
                     per_cycle=[move(1, tcdcai, tcdcao), move(1, bo, bi)], publish_extent=True)
    uptake = cycle(rate=_capacity * (co / half) * (bi / base),
                   per_cycle=[move(1, co, ci), move(1, bi, bo)], publish_extent=True)
    release = cycle(rate=_capacity * (ci / half) * (bo / base),
                    per_cycle=[move(1, ci, co), move(1, bo, bi)], publish_extent=True)


surface = cell.stock(cytosol, "surface_oatp1b3", U)
parts: tuple[Component, ...] = (
    SinusoidalExchange(active=surface, bi=bicarbonate, bo=outside, ci=cholate, co=ca_in,
                       gcai=gca, gcao=gca_in, tcai=tca, tcao=tca_in, tcdcai=tcdca, tcdcao=tcdca_in),
    Access(pool=gca).named("cytosolic_gca_access"),
    Access(pool=ca_in).named("sinusoidal_cholate_access"),
    synthesis(surface, 0 * U / T, source="Optional hepatic surface pulse."),
    degradation(surface, 0.05 / T, source="Assume 20 T residence at the sinusoidal face."),
)
start: dict[Stock, Quantity] = {surface: 0 * U}

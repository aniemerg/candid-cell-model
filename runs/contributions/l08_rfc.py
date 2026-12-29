"""MAR00050 SLC19A1. Resolve the anion antiport in the title
with thiamine diphosphate rather than water as counter-substrate.
PMID 35952336 supports human RFC-dependent TPP efflux in HEK293.
PMC3770294 reports 3–7 µM for reduced folate entry. Choose 5 µM
at 1 µM/U. Assume one-for-one exchange in a neutral-pH bath,
with a buffered charge difference and no SLC44A4 in this case.
Only exchangeable 5-formyl-THF monoglutamate is represented.

At fixed available TPP compare MTHFS flux and PDC cofactor
delivery as external 5-formyl-THF rises. Track each net folate
entering against one TPP released. No water stock is debited.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_mthfs import stored
from runs.contributions.l06_tpk1 import tpp_c
from runs.contributions.l08_slc44a4 import lumen
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReducedFolateExchange(Component):
    source = (
        "Assume equal effective volumes, equal face affinities, "
        "1 U TPP midpoint and 1/T maximum as for SLC44A4. "
        "No obligatory interaction with intracellular kinases."
    )
    carrier: Stock = reads_amount(U)
    fi: Stock = reads_amount(U)
    fo: Stock = reads_amount(U)
    ti: Stock = reads_amount(U)
    to: Stock = reads_amount(U)
    folate_half = parameter(5 * U, within=(0.001, 1000))
    tpp_half = parameter(1 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _capacity = turnover * carrier / (1 + fi / folate_half + ti / tpp_half) / (
        1 + fo / folate_half + to / tpp_half
    )
    entry = cycle(rate=_capacity * fo / folate_half * ti / tpp_half,
                  per_cycle=[move(1, fo, fi), move(1, ti, to)], publish_extent=True)
    exit_cell = cycle(rate=_capacity * fi / folate_half * to / tpp_half,
                      per_cycle=[move(1, fi, fo), move(1, to, ti)], publish_extent=True)


active = cell.stock(cytosol, "surface_slc19a1", U)
outside = cell.stock(cytosol, "outside_5_formyl_thf", U)
parts: tuple[Component, ...] = (
    ReducedFolateExchange(carrier=active, fi=stored, fo=outside, ti=tpp_c, to=lumen),
    Access(pool=lumen).named("external_thiamine_diphosphate_access"),
    synthesis(active, 0 * U / T, source="Optional surface RFC cohort."),
    degradation(active, 0.05 / T, source="Borrow SLC44A4 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, outside: 0 * U}

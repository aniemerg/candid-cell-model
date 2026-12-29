"""PMID 30168418 places PPP1R35 downstream of RTTN and upstream
of CEP295 during elongation in human cells. Extend the prior-cycle
cohort of l12_cep295 to an earlier CEP135-positive stage. Supply
these precursors instead of equal direct competent wall input,
separate from current daughters. No direct CEP295 binding or PP1
catalytic role inferred.

Compare CEP192 use and CEP63 availability at fixed RTTN across
PPP1R35 pulses. Count one RTTN set from prepared onward and one
stably incorporated PPP1R35 set from competent wall onward including
primed and converted sites. Existing wall inputs include both sets.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l12_cep295 import wall
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ElongationCompetence(Component):
    source = (
        "Assume stable recruitment in a single maturation interval "
        "with permissive CPAP and wall tubulin. Use one effective "
        "set per wall at the CEP295 encounter scale 1/(U T) for both "
        "steps. Competence tracks recruitment, not physical length."
    )
    early: Stock = reads_amount(U)
    rotatin: Stock = reads_amount(U)
    prepared: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    recruit = parameter(1 / (U * T), nonnegative=True)
    anchor = cycle(rate=recruit * early * rotatin, per_cycle=[move(1, early, prepared), spend(1, rotatin)])
    mature = cycle(rate=recruit * prepared * regulator, publish_extent=True,
                   per_cycle=[move(1, prepared, competent), spend(1, regulator)])


early, rttn, prepared, regulator = states = tuple(cell.stock(cytosol, name, U) for name in (
    "prior_wall_before_rttn", "available_rttn_sets", "prior_wall_rttn", "available_ppp1r35_sets",
))
parts: tuple[Component, ...] = (
    ElongationCompetence(early=early, rotatin=rttn, prepared=prepared, regulator=regulator, competent=wall),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

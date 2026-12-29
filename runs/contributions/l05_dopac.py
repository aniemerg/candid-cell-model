"""Human-GEM MAR06760 RHEA:69081. Select cytosolic ALDH1A1
for the dopamine cohort on the basis of PMC3995134, extrapolating
mouse dopamine metabolism instead of inferring class 3 activity.
PMC5067323 Fig 1 motivates MAOA then ALDH then COMT. Assume dilute
catechols and negligible retinal and phenylacetaldehyde competition.

Compare VMAT1 loading and NADH production with variable MAOA
supply. One catechol ring passes through DOPAL and DOPAC to
homovanillate. Ammonium carries the nitrogen. FAD recovery in
l10_maoa supplies peroxide, and methylation spends one SAM.
Buffer water, Mg and protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions import l07_comt as comt, l10_maoa as mao
from runs.contributions.l10_phenylacetate import AromaticOxidation, active, nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DopamineDeamination(Component):
    source = "Borrow l10_maoa serotonin dilute rate of 1/(U T) and rapid imine hydrolysis."
    resting: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    dopamine: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    deaminate = cycle(rate=activity * resting * dopamine,
                      per_cycle=[move(1, resting, reduced), move(1, dopamine, aldehyde),
                                 form(1, ammonium)], publish_extent=True)


class DopaldehydeOxidation(AromaticOxidation):
    source = "Borrow phenylacetaldehyde 0.55 U midpoint and 1/T turnover as aromatic substrate proxies."


class DopacMethylation(comt.MembraneCOMT):
    source = "Assume l07_comt dopamine and SAM scales and meta selectivity also apply to trace DOPAC."


aldehyde, acid, hva = states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "3_4_dihydroxyphenylacetaldehyde", "3_4_dihydroxyphenylacetate", "homovanillate",
    )
)
parts: tuple[Component, ...] = (
    DopamineDeamination(resting=mao.resting, reduced=mao.reduced, dopamine=comt.cargo,
                        aldehyde=aldehyde, ammonium=mao.ammonium),
    DopaldehydeOxidation(enzyme=active, aldehyde=aldehyde, acid=acid, nad=nad, nadh=nadh, km=0.55 * U),
    DopacMethylation(enzyme=comt.enzyme, dopamine=acid, product=hva, donor=comt.sam, spent=comt.sah),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

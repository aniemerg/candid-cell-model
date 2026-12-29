"""Excess cysteine goes to lanthionine and hydrogen sulfide, which SQOR oxidizes.

R-HSA-1614591 (Reactome release 99, Degradation of cysteine and homocysteine):
excess cysteine yields lanthionine and H2S, with cystathionine gamma-lyase as
the catalyst, citing PMID 19261609 (Singh et al. 2009, J Biol Chem; the
relative contributions of CBS and this enzyme to H2S biogenesis, measured
with purified human enzymes) and PMID 10212249.

l06_cth has cytosolic CTH make cysteine from cystathionine and feed it to GCL
and glutathione synthesis, and l01_sqor oxidizes matrix sulfide with
glutathione to the persulfide. The reaction between them was missing. Add it:
two cysteines give one lanthionine and one H2S, and the gas equilibrates
across the mitochondrial boundary into the matrix sulfide pool that SQOR and
the other matrix sulfur routes use.

So a cysteine load now has a second fate besides glutathione, those two
routes compete for the pool, and the sulfur arrives where SQOR can draw on it
with matrix glutathione. Cysteine is absent by default until cystathionine is
supplied, so the default cell is unchanged.

CBS makes H2S as well and is left out, so this cohort underestimates total
production; PMID 19261609 partitions the two activities, which was not read
beyond the title. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l01_sqor import sulfide
from runs.contributions.l06_cth import cth, cysteine
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CysteineDesulfhydration(Component):
    source = (
        "R-HSA-1614591 for the stoichiometry and the catalyst. No rate is "
        "taken from the cited papers. Assume second order in cysteine, since "
        "two are condensed, with 0.1/(U² T) at unit enzyme, a tenth of the "
        "scales this cell uses elsewhere, so the route stays minor beside "
        "glutathione synthesis unless cysteine builds up. That ordering is "
        "the sense of 'excess cysteine' in the event title, not a measured "
        "threshold. The enzyme is read and retained and the pyridoxal "
        "phosphate cofactor is implicit, as in l06_cth."
    )
    enzyme: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    lanthionine: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    condense = cycle(rate=activity * enzyme * cysteine * cysteine,
                     per_cycle=[spend(2, cysteine), form(1, lanthionine), form(1, gas)],
                     publish_extent=True)


class SulfideEquilibration(Component):
    source = (
        "Assume the dissolved gas crosses the mitochondrial boundary freely "
        "and reversibly, with a 1 T transfer at unit amounts in each "
        "direction, so the matrix pool that SQOR draws on follows the "
        "cytosolic one. No membrane potential, pH partition between H2S and "
        "HS-, or carrier is resolved."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    transfer = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=transfer * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=transfer * inside)


lanthionine = cell.stock(cytosol, "lanthionine", U)
gas = cell.stock(cytosol, "sulfide", U)
# CTH, cysteine and the matrix sulfide keep their declarations, starting
# amounts and policies with their owners, l06_cth and l01_sqor.
parts: tuple[Component, ...] = (
    CysteineDesulfhydration(enzyme=cth, cysteine=cysteine, lanthionine=lanthionine,
                            gas=gas).named("l09_cth_lanthionine_h2s"),
    SulfideEquilibration(outside=gas, inside=sulfide).named("l09_sulfide_equilibration"),
    Access(pool=gas).named("l09_cytosolic_sulfide_access"),
)
# Two cysteine sulfurs per event: one stays in the lanthionine and one leaves
# as sulfide, counted in the cytosolic pool until it reaches the matrix.
start: dict[Stock, Quantity] = {lanthionine: 0 * U, gas: 0 * U}

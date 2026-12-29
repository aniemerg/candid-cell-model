"""PMC3754886 and doi:10.1242/jcs.161463. CAVIN3 and CAVIN2
occupy distinct CAVIN1-containing coat units. Use the approximate
3:1 CAVIN1:CAVIN3 ratio for a matched coat allotment, without
asserting a soluble tetramer. Assume a competent membrane patch and
reversible retention. Restrict direct insulin-responsive nuclear
delivery to the existing CAVIN2 cohort for this comparison. Any
difference in delivery competence is unmeasured.

Compare CAVIN3 availability at equal mobile CAVIN1 and CAVIN2
for coat composition and nuclear PTRF. Count three CAVIN1 per
CAVIN3 unit and two per CAVIN2 unit alongside nuclear forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_cavin2 as coat
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Cavin3Allocation(Component):
    source = "Match CAVIN2 unit pool capture time of 1 T and assume 2 T coat residence."
    mobile: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=capture * mobile * mobile * mobile * partner,
                     per_cycle=[spend(3, mobile), spend(1, partner), form(1, occupied)])
    detach = cycle(rate=release * occupied,
                   per_cycle=[spend(1, occupied), form(3, mobile), form(1, partner)])


partner = cell.stock(cytosol, "available_cavin3", U)
occupied = cell.stock(cytosol, "caveolar_cavin1_cavin3", U)
parts: tuple[Component, ...] = (
    Cavin3Allocation(mobile=coat.mobile, partner=partner, occupied=occupied),
    # The coat unit is now spent by disassembly here and by cavicle budding
    # in l12_cavin3_cavicle (PMID 19262564), so its owner carries the one
    # allocation policy for it.
    Access(pool=occupied).named("cavin3_coat_access"),
)
start: dict[Stock, Quantity] = {partner: 0 * U, occupied: 0 * U}

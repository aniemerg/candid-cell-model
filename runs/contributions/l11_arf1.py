"""Finite pulse of activated ARF1 on the cytosolic face of Golgi membranes.

Compare COPI retrieval of eligible cargo while varying GAP supply. Follow
one round of bound GTP hydrolysis without nucleotide exchange, so the sum
of GDP- and GTP-bound ARF1 stays fixed. Bound guanine never enters the free
nucleotide pool. The start is an illustrative 1 U activated cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ArfHydrolysis(Component):
    source = (
        "R03 CPX-3961 Description suggests a possible Rab GEF. Instead use "
        "the reconstituted ARF1 GAP activity and structure in "
        "doi:10.1038/s41467-021-24081-0. Count active C9orf72-SMCR8-WDR41 "
        "units, leaving (0) multiplicities unresolved. Access to this Golgi "
        "pulse is hypothetical. Neglect spontaneous hydrolysis, phosphate "
        "and water. Assume 2 T mean active duration at unit GAP, comparable "
        "to coat transit. No measured rate transferred."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = flow(
        source=active, target=inactive, rate=activity * enzyme * active, publish_total=True,
    )


gap = cell.stock(cytosol, "active_c9orf72_smcr8_wdr41", U)
active = cell.stock(cytosol, "golgi_arf1_gtp", U)
inactive = cell.stock(cytosol, "arf1_gdp", U)
switch = ArfHydrolysis(enzyme=gap, active=active, inactive=inactive)
supply = synthesis(gap, 0.1 * U / T, source="Assume steady assembly balancing loss at 1 U.")
loss = degradation(gap, 0.1 / T, source="Assume 10 T lifetime, five times the switch duration.")
# This activated pulse is spent by the GAP above and by every component
# that hydrolyses or consumes ARF1-GTP: AP-1 and AP-4 recruitment
# (l09_ap1_vamp4, l09_ap4_app), p24 carrier return (l11_p24) and the
# coatomer-dependent ARFGAP3 of l08_arfgap3. Declare the one allocation
# policy here, in the owner, as l11_copii does for coat capacity.
parts: tuple[Component, ...] = (switch, supply, loss, Access(pool=active, ceiling=1 / T).named("golgi_arf1_gtp_access"))
start: dict[Stock, Quantity] = {gap: 1 * U, active: 1 * U, inactive: 0 * U}

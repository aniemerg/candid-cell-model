"""PMC3321009 Fig 4, mouse adipocytes. Cavin2 supports membrane
localization of Cavin1. PMC4987143 links intact caveolae to insulin
responsive PTRF regulation and nuclear PTRF to rRNA synthesis.
Use this direction for an optional human adipocyte pulse. Approximate
the variable coat ratio (PMC3754886) by two CAVIN1 and one CAVIN2
on an available caveolin patch. Assume sufficient caveolin and lipids.

Use surface INSR activity as an upstream signal for nuclear delivery
from a competent patch. Lump intervening signaling and import, without
assigning direct phosphorylation to INSR. Assume both CAVIN1 molecules
enter during a productive event and CAVIN2 returns to cytosol. No
nuclear return in this short pulse. Compare CAVIN2 amounts at equal
mobile PTRF and insulin for terminal Pol I and extended 47S. Count
two PTRF per coat plus mobile, nuclear and polymerase-bound forms.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_cavin1 as ptrf, l06_insr as signal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CaveolarPtrf(Component):
    source = "Assume 1 T unit-input patch formation and stimulated transit, 2 T unstimulated residence."
    mobile: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=capture * mobile * mobile * partner,
                     per_cycle=[spend(2, mobile), spend(1, partner), form(1, coat)])
    detach = cycle(rate=release * coat,
                   per_cycle=[spend(1, coat), form(2, mobile), form(1, partner)])
    transport = cycle(rate=entry * receptor * coat,
                      per_cycle=[spend(1, coat), form(2, nuclear), form(1, partner)], publish_extent=True)


mobile, partner, coat = (cell.stock(cytosol, key, U) for key in
                         ("mobile_cavin1", "available_cavin2", "caveolar_cavin1_cavin2"))
parts: tuple[Component, ...] = (
    Access(pool=coat).named("cavin_coat_access"),
    CaveolarPtrf(mobile=mobile, partner=partner, coat=coat, receptor=signal.active, nuclear=ptrf.factor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, partner, coat)}

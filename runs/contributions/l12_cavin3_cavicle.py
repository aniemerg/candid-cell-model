"""Q969G5. CAVIN3 stays with a budded caveola and its microtubule trip.

The record supplied with this question, PMID 19262564 (McMahon et al.,
EMBO J 2009;28:1001-1015, SRBC/cavin-3 as a caveolin adapter), reports
no EPS15L1 contact and no consequence for one: it characterises SRBC as
a PKC-binding STICK family member that co-precipitates with caveolin-1
through a leucine zipper required both for that binding and for
caveolar localisation, shows that SRBC stays with caveolin when
caveolae bud off as vesicles called cavicles, that cavicles move along
microtubules, and that without SRBC cavicle traffic is markedly
impaired. The Q9UBC2 partner candidate is therefore left out rather
than given an invented consequence; whether CAVIN3 and EPS15L1 touch is
unknown here, not zero. What the record does support, and what the cell
did not have, is the trafficking step, so that is what this module adds.

The cell already carries the CAVIN3-containing coat unit: l04_cavin3
assembles caveolar_cavin1_cavin3 from three mobile CAVIN1 and one
CAVIN3 and lets it come apart again. This module lets such a unit bud
as a cavicle, make microtubule-dependent runs, and rejoin the surface
coat pool, with CAVIN3 and the three CAVIN1 retained throughout, as the
paper's co-residence with caveolin requires. Because only a
CAVIN3-containing unit can bud here, the whole route is gated on CAVIN3
supply, which is the paper's loss-of-function result: no CAVIN3, no
cavicle traffic. Runs also require microtubule polymer, so the route is
off in a cell with no track.

What another component sees. A unit in transit is out of
caveolar_cavin1_cavin3, so l04_cavin3 cannot return its three CAVIN1 to
mobile_cavin1 while the cavicle is away, and the CAVIN2 coats of
l04_cavin2, the CAVIN4 coats and the insulin-driven nuclear PTRF route
all draw on that same mobile CAVIN1. A docked cavicle also holds one
mobile kinesin-1 away from the SYNE4, mitochondrial and other cargo
routes on that pool, and each run spends one pooled ATP equivalent.

Measured in the source: the impaired cavicle traffic after SRBC loss,
the leucine-zipper requirement, and the microtubule dependence of
cavicle movement. Not in it: any rate, velocity, run length, the motor's
identity, or what triggers budding. The mobile kinesin-1 pool stands in
for the plus-end motor and is the first thing to replace if the motor is
identified; minus-end movement, the PKCdelta contact and caveolin itself
are left out, and the budding and rejoining constants absorb the
unresolved trigger and the fusion step. Position is not tracked, so the
run count is the traffic readout, as for the other transport modules here.

Implemented and parse-checked only; not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l04_cavin3 import occupied
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CavicleTraffic(Component):
    """Budding, motor-driven runs and return of a CAVIN3-bearing cavicle.

    Assumed: 0.1/T budding, a slow tenth of the coat pool per T, since
    the source names no trigger and most caveolae stay at the surface;
    0.5/T rejoining, the 2 T residence used throughout these modules.
    Borrowed: 1/(U T) motor docking and 1/(U T) run at unit ATP with a
    1 U half-scale for track, from l01b_kif5c_trak1, and one lumped ATP
    hydrolysis per completed run. Track is read, not reserved, as in the
    mitochondrial routes. The coat unit keeps its three CAVIN1 and one
    CAVIN3 in every state, so no CAVIN1 is released mid-trip.
    """
    coat: Stock = reads_amount(U)
    budded: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    budding = parameter(0.1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    fusion = parameter(0.5 / T, nonnegative=True)
    bud = cycle(rate=budding * coat, per_cycle=[move(1, coat, budded)])
    dock = cycle(rate=docking * budded * motor,
                 per_cycle=[move(1, budded, loaded), spend(1, motor)])
    run = cycle(rate=travel * loaded * atp * track / (track + half),
                per_cycle=[move(1, loaded, budded), move(1, atp, adp), form(1, pi),
                           form(1, motor)], publish_extent=True)
    rejoin = cycle(rate=fusion * budded, per_cycle=[move(1, budded, coat)], publish_extent=True)


budded = cell.stock(cytosol, "cavicle_cavin1_cavin3", U)
loaded = cell.stock(cytosol, "cavicle_cavin1_cavin3_kinesin1", U)
parts: tuple[Component, ...] = (
    CavicleTraffic(coat=occupied, budded=budded, motor=mobile, loaded=loaded, track=polymer,
                   atp=atp_c, adp=adp_c, pi=phosphate_c).named("l12_cavin3_cavicle_traffic"),
    Access(pool=budded).named("l12_cavin3_cavicle_access"),
    Access(pool=loaded).named("l12_cavin3_cavicle_motor_access"),
)
# The mobile kinesin-1 share lives in l01_syne4 and the coat unit now
# carries its one policy in l04_cavin3, its owner. Neither is duplicated.
# Count a cavicle once toward CAVIN3 and three times toward CAVIN1, and a
# docked cavicle once more toward kinesin-1.
# Compare run count, surface coat units and mobile CAVIN1 across CAVIN3
# input at fixed CAVIN1, and against a run with no microtubule polymer.
start: dict[Stock, Quantity] = {budded: 0 * U, loaded: 0 * U}

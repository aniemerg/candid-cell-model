"""Q8NF91. PMC4299143 supports kinesin light chain-dependent
nuclear recruitment by nesprins during mammalian muscle development.
Resolve accessible nesprin-1 on assembled SUN-bound envelope sites
using the cytosolic-face convention of l01_syne4. Assume one motor
per site and one lattice contact per engaged motor. No inference
of displacement, force, or transfer of hepatocyte lifetimes.

With competing SYNE4 and axonal pulses off, vary these sites and
compare free kinesin and polymer available for disassembly. Count a
polymer dimer in each engaged state, a mobile kinesin equivalent in
both motor-bearing states and one ATP per representative step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MuscleEnvelope(Component):
    source = __doc__
    site: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Borrow SYNE4 docking and ATP turnover, and assume track
    # encounters and dwell on the same scale. Buffer water.
    limit = parameter(2 / T, nonnegative=True)
    access = share(docked, capacity=limit * docked, grant=proportional)
    # Motor docking here and SUN2 uncoupling in l12b_syne1_sun2 both draw on free sites.
    site_access = share(site, capacity=limit * site, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=bind * site * motor, per_cycle=[move(1, site, docked), spend(1, motor)])
    release = cycle(rate=off * docked, per_cycle=[move(1, docked, site), form(1, motor)])
    contact = cycle(rate=bind * docked * track, per_cycle=[move(1, docked, engaged), spend(1, track)],
                    publish_extent=True)
    leave = cycle(rate=off * engaged, per_cycle=[move(1, engaged, docked), form(1, track)])
    step = cycle(rate=turnover * engaged * atp, per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)


sites, docked, engaged = (
    cell.stock(cytosol, name, U) for name in (
        "envelope_syne1_sites", "syne1_kinesin1", "syne1_kinesin1_track_contact",
    )
)
parts: tuple[Component, ...] = (
    MuscleEnvelope(site=sites, motor=mobile, docked=docked, track=polymer, engaged=engaged,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, docked, engaged)}

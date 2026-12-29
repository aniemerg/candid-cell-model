"""Q9UL03, PMIDs 33243860 and 34004147. INTS6 recruits PP2A and
opposes CDK9-dependent pause release. Resolve an optional Integrator
subpopulation engaging one nuclear PP2A A/C core and one INTS6.
Use available INTS11-containing units as scaffold equivalents. Assume
one INTS5:INTS8 shoulder from the shared snRNA processing pool.
PMID 32966759 supports INTS8-dependent PP2A recruitment. Assume the
same mobile shoulder can serve either function and is retained until
PP2A release. Count assembled in the shoulder balance alongside both
snRNA-bound states. These units are unavailable to U1/U2
processing or unassisted termination until dissociation.

On this subpopulation account for a single CDK9 substrate phosphate
before escape. PMID 38570683 supports nascent RNA cleavage
and Pol II release by Integrator. Resolve a fraction of resets on
INTS12-bearing INTAC into termination. Assume equal partition and
1 T between phosphate release and cleavage. No direct catalysis
by INTS12. Each committed particle holds a Pol II and a whole
INTAC. One aborted transcript equivalent counts the two cleavage
fragments together. Compare INTS12 input at matched INTS6 for Pol II
reuse versus pause recovery. Unprimed termination stays in l06_wdr73.
A successful escape retains phosphate outside tracking as in the
background productive pool. Compare 0 and 0.25 U INTS6 at matched
Integrator for snRNA capture, productive Pol II and ACTB precursor.
Include primed in the Pol II balance and assembled in all four
partner totals. Redirect only the T2b fraction of baseline release on affected
pauses. BRD4 and other CDK9 forms are unchanged. Assume a 1 U
half-saturation for both checkpoint occupancy and ATP availability.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, flow, form, move, parameter, proportional, reads_amount, reads_flow, share, spend
from runs import accessibility as pol
from runs.contributions import l06_wdr73 as nuclease, l09_b56a as phosphatase
from runs.contributions.l04_ints11 import shoulder
from runs.nuclear_inventory import cell, nucleus


class PauseOpposition(Component):
    source = (
        "Assume 1 T unit-pool assembly and 2 T residence, with a 1 T "
        "escape versus 1 T unit PP2A reset. Use basal release scale "
        "for transfer at unit kinase and ATP. Exchange nuclear adenylates rapidly."
    )
    adaptor: Stock = reads_amount(U)
    integrator: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    direct: Flow = reads_flow(U / T)
    _fraction = assembled / (assembled + 1 * U)
    _transfer = pol.elongation.basal * pol.elongation.relative_activity * kinase * paused * _fraction
    redirect = control(target=direct, replace=direct.baseline - _transfer)
    removal = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(primed, capacity=ceiling * primed, grant=proportional)
    join = cycle(rate=binding * integrator * adaptor * core * module / (1 * U),
                 per_cycle=[spend(1, integrator), spend(1, adaptor), spend(1, core), spend(1, module), form(1, assembled)])
    split = cycle(rate=off * assembled,
                  per_cycle=[spend(1, assembled), form(1, integrator), form(1, adaptor), form(1, core), form(1, module)])
    mark = cycle(rate=_transfer * atp / (atp + 1 * U),
                 per_cycle=[move(1, paused, primed), move(1, atp, adp)])
    committed: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    aborted: Stock = reads_amount(U)
    fraction = parameter(0.5, within=(0, 1))
    cutting = parameter(1 / T, nonnegative=True)
    commit = cycle(rate=fraction * removal * assembled * primed,
                   per_cycle=[move(1, primed, committed), spend(1, assembled), form(1, pi)])
    terminate = cycle(rate=cutting * committed,
                      per_cycle=[move(1, committed, free), form(1, assembled), form(1, aborted)],
                      publish_extent=True)
    reset = cycle(rate=(1 - fraction) * removal * assembled * primed,
                  per_cycle=[move(1, primed, paused), form(1, pi)], publish_extent=True)
    release = flow(source=primed, target=productive, rate=escape * primed)


adaptor = cell.stock(nucleus, "available_ints6", U)
assembled = cell.stock(nucleus, "ints6_integrator_pp2a", U)
primed = cell.stock(nucleus, "ints6_pause_cdk9_p", U)
committed = cell.stock(nucleus, "intac_pol_ii_after_reset", U)
aborted = cell.stock(nucleus, "intac_aborted_transcript_equivalents", U)
from runs.contributions.l09_turnover import Access

parts: tuple[Component, ...] = (
    Access(pool=assembled).named("intac_pause_access"),
    PauseOpposition(committed=committed, free=pol.free, aborted=aborted,
                    direct=pol.elongation.release, adaptor=adaptor, integrator=nuclease.active, core=phosphatase.core,
                    assembled=assembled, module=shoulder, kinase=pol.active_t2b, paused=pol.paused, primed=primed,
                    productive=pol.productive, atp=pol.atp_c, adp=pol.adp_c, pi=pol.phosphate_c),
)
start: dict[Stock, Quantity] = {committed: 0 * U, aborted: 0 * U, adaptor: 0 * U, assembled: 0 * U, primed: 0 * U}



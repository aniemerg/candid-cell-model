"""OmniPath O75116/Q14CB8, PMID 29420299. Lymphocyte early
mitosis. ROCK primes S422 before the CDK1 pulse. Use ROCK2
conditionally with RhoA-GTP as in l12_rock2. Treat T404/T476 as
a joint CDK1 step. 14-3-3 docking protects these marks and
limits membrane access. No change to intrinsic GAP activity.

At matched cyclin B-CDK1 vary YWHAG supply. Compare RhoA-GTP
and MYPT1 phosphorylation. Count a closed GAP cohort, one dimer
per bound state and 0,1,2,3 phosphates for bare,S,T,ST. Each
GAP turnover returns RhoA-GDP plus Pi, separate from Pi released
by phosphate removal. Assume rapid mixing at mitotic entry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_arhgap18 import membrane
from runs.contributions.l05_mitf_ywha import AdapterBinding, gamma
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_rock2 import kinase, signal, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticGate(Component):
    source = (
        "Assume direct ROCK2 at low GAP occupancy with RhoA "
        "midpoint 1 U, 1/(U² T) transfer and 2 T exposed mark "
        "reset by buffered phosphatases. Borrow ARHGAP18 GTP "
        "hydrolysis scale. Assume rapid cortical recruitment of "
        "only adapter-free, T-unmodified GAP. Water buffered."
    )
    rock: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    ser: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=activity * rock * rho / (1 * U + rho) * bare * atp,
                  per_cycle=[move(1, bare, ser), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * ser, per_cycle=[move(1, ser, bare), form(1, pi)])


class MitoticThreonines(Component):
    source = (
        "Assume rapid second transfer, same kinase coefficient "
        "as S422, joint removal after 2 T when exposed. Hold both "
        "marks until dissociation in the bound limit."
    )
    cdk: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * cdk * substrate * atp,
                 per_cycle=[move(1, substrate, marked), move(2, atp, adp)], publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, substrate), form(2, pi)])


class GapDocking(AdapterBinding):
    source = "Use gamma as representative 14-3-3 dimer. Borrow MITF binding and 2 T residence."


bare, s, t, st, bound, protected = states = tuple(
    cell.stock(cytosol, "arhgap19_" + label, U) for label in (
        "free", "ps422", "pt404_pt476", "triple", "ps422_gamma", "triple_gamma",
    )
)


class CorticalEncounter(Component):
    source = (
        "Q14CB8 PMID 24259668. Select cortical RhoA, with no "
        "RAC1 assignment. Assume one active RhoA per available "
        "GAP and no kinase or adapter access while engaged. "
        "Capture at 2/(U T) with 1/T escape and catalysis gives "
        "the ARHGAP18 dilute slope of 1/(U T). Count each held "
        "unit as GTP-loaded but unavailable for ROCK2 activation."
    )
    available: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    gap = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * available * rho, per_cycle=[move(1, rho, held), spend(1, available)])
    off = cycle(rate=escape * held, per_cycle=[move(1, held, rho), form(1, available)])
    hydrolyze = cycle(rate=gap * held,
                      per_cycle=[move(1, held, resting), form(1, available), form(1, pi)], publish_extent=True)


engaged = cell.stock(cytosol, "arhgap19_rhoa_gtp", U)
engaged_s = cell.stock(cytosol, "arhgap19_ps422_rhoa_gtp", U)
parts: tuple[Component, ...] = (
    *(CorticalEncounter(available=x, rho=signal, held=y, resting=membrane, pi=phosphate_c)
      .named("arhgap19_rhoa_" + label) for x, y, label in ((bare, engaged, "bare"), (s, engaged_s, "ser"))),
    MitoticGate(rock=kinase, rho=signal, bare=bare, ser=s,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    *(MitoticThreonines(cdk=pair, substrate=a, marked=b, atp=atp_c, adp=adp_c,
                        pi=phosphate_c, reset=k / T).named("arhgap19_cdk_" + label)
      for a, b, k, label in ((bare, t, 0.5, "bare"), (s, st, 0.5, "ser"), (bound, protected, 0, "bound"))),
    GapDocking(factor=s, vacant=gamma, bound=bound).named("arhgap19_gamma"),
    GapDocking(factor=st, vacant=gamma, bound=protected).named("arhgap19_triple_gamma"),
    *(Access(pool=x).named("arhgap19_access_" + label) for x, label in (
        (bare, "bare"), (s, "ser"), (st, "triple"), (bound, "bound"), (protected, "protected"),
        (engaged, "rhoa"), (engaged_s, "rhoa_ser"),
    )),
)
start: dict[Stock, Quantity] = {x: 0 * U for x in (*states, engaged, engaged_s)}

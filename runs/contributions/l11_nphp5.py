"""Optional ciliary transition zone. No ciliary cohort in the reference cell.

Supply CEP290 sites, NPHP5 and a BBS2-bearing cohort alongside l12_cplane.
Free + bound conserves each binding partner. Entry redistributes a separate
cargo cohort and reads basal IFT-A without consuming train components.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l12_cplane import localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ZoneRecruitment(Component):
    source = (
        "CPX-2536 Description (ECO:0000353), CEP290 recruitment of NPHP5. "
        "Both multiplicities unresolved. Assume one available binding site "
        "per recruited unit, implicit calmodulin competition. Synthetic "
        "on and off scales borrowed from CPLANE peripheral IFT recruitment."
    )
    sites: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    bind = cycle(
        rate=association * sites * free,
        per_cycle=[spend(1, sites), spend(1, free), form(1, bound)],
    )
    dissociate = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, sites), form(1, free)],
    )


class SelectiveEntry(Component):
    source = (
        "PMC4380068, human RPE-1 ciliary BBS2 localization depends on "
        "NPHP5. Model effective access of BBS2-bearing material only. "
        "BBSome integrity and actual passage are unresolved. Basal "
        "peripheral IFT-A as a permissive factor is a hypothesis. Assume "
        "one T entry time at unit gate and IFT supply and slower return."
    )
    gate: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(1 / (U * U * T), nonnegative=True)
    exit_rate = parameter(0.25 / T, nonnegative=True)
    enter = flow(
        source=waiting, target=inside, rate=entry * gate * basal * waiting, publish_total=True,
    )
    leave = flow(source=inside, target=waiting, rate=exit_rate * inside, publish_total=True)


sites = cell.stock(cytosol, "available_cep290_sites", U)
free = cell.stock(cytosol, "free_nphp5", U)
bound = cell.stock(cytosol, "transition_zone_nphp5", U)
waiting = cell.stock(cytosol, "waiting_bbs2_cohort", U)
inside = cell.stock(cilium, "ciliary_bbs2_cohort", U)
recruitment = ZoneRecruitment(sites=sites, free=free, bound=bound)
traffic = SelectiveEntry(gate=bound, basal=localized, waiting=waiting, inside=inside)
parts: tuple[Component, ...] = (recruitment, traffic)
start: dict[Stock, Quantity] = {s: 0 * U for s in (sites, free, bound, waiting, inside)}

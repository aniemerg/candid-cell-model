"""Q8IXQ9 RHEA:54192 twice. Human METTL20, PMC4281744.
Track completed trimethylation of both ETF beta lysines 200 and
203 on oxidized matrix heterodimer. Follow marked ETF through
MCAD here. The same paper also reports reduced transfer from
glutaryl-CoA dehydrogenase, which l03_gcdh_marked_etf adds, so
marked ETF now has two donors and needs a policy. Other
ETF-dependent donors are left out rather than inferred from these
two experiments.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l03_mettl8 import sam, sah
from runs.contributions.l09_turnover import Access
from runs.contributions import l10_etf as etf
from runs.contributions.l10_respiration import ubiquinol, ubiquinone
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ETFModification(Component):
    source = (
        "Assume initially unmodified ETF, fast intervening methyl "
        "steps, buffered protons. Use unit half response to donor and "
        "1/6 T^-1 completion at unit substrate and saturated SAM to "
        "represent six sequential transfers at nominal 1/T."
    )
    writer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    activity = parameter(1 / (6 * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * writer * substrate * donor / (1 * U + donor),
        per_cycle=[move(1, substrate, product), move(6, donor, released)], publish_extent=True,
    )


active = cell.stock(matrix, "matrix_etfbkmt", U)
marked = cell.stock(matrix, "oxidized_etf_beta_6me", U)
radical = cell.stock(matrix, "etf_semiquinone_beta_6me", U)
route = ETFModification(writer=active, donor=sam, released=sah, substrate=etf.oxidized, product=marked)
# Reported inhibition motivates a sensitivity case of half the
# unmarked MCAD coefficient. Assume unchanged ETFDH turnover.
class ModifiedAcceptor(Component):
    source = "PMC4281744, illustrative 50% of the MCAD slope in l10_etf."
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    enoyl: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    radical: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    accept = cycle(
        rate=activity * active * donor * oxidized,
        per_cycle=[spend(1, donor), spend(2, oxidized), form(1, enoyl), form(2, radical)],
        publish_extent=True,
    )


accept = ModifiedAcceptor(
    active=etf.mcad, donor=etf.octanoyl, enoyl=etf.octenoyl, oxidized=marked,
    radical=radical,
).named("marked_etf_accept")
deliver = etf.ETFDehydrogenase(
    active=etf.etfdh, radical=radical, oxidized=marked, q=ubiquinone, qh2=ubiquinol,
).named("marked_etf_deliver")
parts: tuple[Component, ...] = (
    route, accept, deliver, Access(pool=etf.octanoyl).named("mcad_octanoyl_access"),
    # MCAD here, ETFDH delivery and GCDH in l03_gcdh_marked_etf all draw.
    Access(pool=marked).named("marked_oxidized_etf_access"),
    Access(pool=radical).named("marked_etf_semiquinone_access"),
    synthesis(active, 0 * U / T, source="Optional matrix pulse without replacement."),
    degradation(active, 0.05 / T, source="Assume NSUN4-like 20 T mean lifetime."),
)
# At fixed octanoyl input compare unit writer vs absence. Total ETF
# across all four states increases by new ETF assembly. Marked ETF equals SAH here / 6.
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, radical: 0 * U}


# ETFBKMT (UniProt Q8IXQ9, RHEA:54192) supplies the matrix pool read by ETFModification.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ETFBKMT", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""Q8IXQ9 RHEA:54192 twice. Human METTL20, PMC4281744.
Track completed trimethylation of both ETF beta lysines 200 and
203 on oxidized matrix heterodimer. Follow marked ETF through
MCAD only. Compare with other ETF-dependent donors absent to
avoid inferring their response from the MCAD experiment.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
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
accept = etf.ETFReduction(
    active=etf.mcad, donor=etf.octanoyl, enoyl=etf.octenoyl, oxidized=marked,
    radical=radical, activity=0.1 / (U * U * T),
).named("marked_etf_accept")
deliver = etf.ETFDehydrogenase(
    active=etf.etfdh, radical=radical, oxidized=marked, q=ubiquinone, qh2=ubiquinol,
).named("marked_etf_deliver")
parts: tuple[Component, ...] = (
    route, accept, deliver, Access(pool=etf.octanoyl).named("mcad_octanoyl_access"),
    synthesis(active, 0 * U / T, source="Optional matrix pulse without replacement."),
    degradation(active, 0.05 / T, source="Assume NSUN4-like 20 T mean lifetime."),
)
# At fixed octanoyl input compare unit writer vs absence. Total ETF
# across all four states stays fixed. Marked ETF equals SAH here / 6.
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, radical: 0 * U}

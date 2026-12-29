"""O60830 PMID 10339406 and PMC4019027. TIMM17B participates
in TIM23 cores with TIMM50 and matrix motor components. Allocate
the same membrane stocks to the two existing assembly orders.
Count PAM-directed partner reservation only with MAGMAS:DNAJC19
available. Do not infer a stable binary complex or direct activation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_timm44 import pair, scaffold
from runs.contributions.l03_timm23_core import timm17b, timm50
from runs.contributions.l09_turnover import Access


class PamReservation(Component):
    source = (
        "Use the one-of-each convention of TIMM23 core assembly. "
        "Choose a 1 U effective midpoint for J module availability "
        "and match the direct core route at unit inputs. Charge the "
        "J module itself only on engagement in l02_timm44."
    )
    subunit: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    reserved: Stock = reads_amount(U)
    k = parameter(2 / (U * T), nonnegative=True)
    reserve = cycle(rate=k * subunit * receptor * available / (1 * U + available),
                    per_cycle=[spend(1, subunit), spend(1, receptor), form(1, reserved)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    PamReservation(subunit=timm17b, receptor=timm50, available=pair, reserved=scaffold),
    Access(pool=timm17b).named("timm17b_access"),
)
# Replace supplied scaffold with free TIMM17B and TIMM50. At fixed
# TIMM23 vary J module and follow COX4I1 sorting versus P5CS import.
# Count one TIMM17B per reservation through completed PAM, distinct
# from each molecule committed to the alternative core assembly.
start: dict[Stock, Quantity] = {}

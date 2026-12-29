"""At matched UMP compare uridine return and CMPK1 demand when
cytosolic CMP rises. One UMP yields one uridine and free phosphate.
UCK1 can recapture the nucleoside at one ATP cost. Retain l11_nt5c3a
site abundance and its CMP law in the low-UMP limit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l06_st6galnac2 import cytosolic_cmp
from runs.contributions.l09_uck1 import uridine
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_nt5c3a import enzyme


class UridineRecovery(Component):
    source = (
        "Human-GEM MAR03970 RHEA:29360. Borrow apparent UMP:CMP Km "
        "ratio 0.32:0.16 mM from partially purified human red-cell "
        "pyrimidine nucleotidase PMID 6311532. Assign to NT5C3A and "
        "anchor at existing CMP 0.8 U to give UMP 1.6 U. Assume "
        "same 1/T turnover, buffered water, negligible feedback on CMP."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(1.6 * U, within=(0.001, 1000))
    release = cycle(
        rate=turnover * sites * substrate / (substrate + km * (1 + competitor / (0.8 * U))),
        per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True,
    )


route = UridineRecovery(
    sites=enzyme, substrate=ump, competitor=cytosolic_cmp, product=uridine, phosphate=phosphate_c,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}

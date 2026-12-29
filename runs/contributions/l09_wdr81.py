"""PMID 26783301 supports Beclin-dependent PI3P regulation by
WDR81 and WDR91 in mammalian cells. PMID 34028500 identifies
WDR91 as a Rab7 effector. Select the accessible endosomal complex
II cohort after HUNK relief. Assume the marked Rubicon remains
compatible with recruitment. Keep ATG14-associated Beclin separate.
Follow PI3P available to PIKfyve at matched PI, ATP and HUNK.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_hunk import marked
from runs.contributions.l08_mcc import gtp
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WdrPair(InhibitorBinding):
    source = "Assume 1:1 pairing at unit encounter rate and 2 T residence."


class EndosomalRestriction(Component):
    source = (
        "Use rapid dilute RAB7-GTP recognition with 1 U midpoint. "
        "Assume one pair masks one BECN1 complex for 2 T. At high "
        "Rab7 and unit pair choose 1 T encounter to compete with "
        "lipid transfer. Return both Rubicon marks intact."
    )
    pair: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * pair * kinase * rab / (1 * U + rab),
                    per_cycle=[move(1, kinase, held), spend(1, pair)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, kinase), form(1, pair)])


w81, w91, pair, held = (
    cell.stock(cytosol, name, U) for name in (
        "available_wdr81", "available_wdr91", "wdr81_wdr91", "wdr81_wdr91_becn1_c2",
    )
)
parts: tuple[Component, ...] = (
    WdrPair(inhibitor=w81, partner=w91, bound=pair),
    Access(pool=pair).named("wdr81_pair_access"),
    EndosomalRestriction(pair=pair, rab=gtp, kinase=marked, held=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (w81, w91, pair, held)}

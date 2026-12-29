"""Compare ABAT substrate and NADPH recovery as NADP+ changes at
fixed SMOX and NAD+. Each C3 aldehyde becomes one beta-alanine,
reducing either NADP+ or NAD+ through separate routes. Restrict to
the low-cofactor regime of the existing cytosolic ALDH9A1 model.
"""
from cellmodel import Component, Quantity, Stock, cycle, move, parameter, reads_amount, U
from runs.contributions.l05_txnrd1 import nadp, nadph
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh9a1 import active, apal, beta, tmabal, reaction


class MinorCofactor(Component):
    source = (
        "Human-GEM MAR04079. PMC6487263 recombinant human ALDH9A1 "
        "NADP+ activity about 2–3% of NAD+ activity. Transfer midpoint "
        "ratio to dilute 3-aminopropanal turnover as an assumption. "
        "Use existing 0.5 U aldehyde scale and APAL weight, with "
        "negligible cofactor displacement and buffered water and H+."
    )
    enzyme: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    competing: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    fraction = parameter(0.025, nonnegative=True)
    _slope = fraction * reaction.relative * reaction.activity
    oxidize = cycle(rate=_slope * enzyme * acceptor * aldehyde
                    / (reaction.half + aldehyde + competing),
                    per_cycle=[move(1, aldehyde, product), move(1, acceptor, reduced)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    MinorCofactor(enzyme=active, aldehyde=apal, competing=tmabal, product=beta,
                  acceptor=nadp, reduced=nadph),
    Access(pool=apal).named("cytosolic_aminopropanal_access"),
)
start: dict[Stock, Quantity] = {}

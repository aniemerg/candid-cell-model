"""Compare E2F masking and CDK4 demand at equal total available RB1
with different initial cytosolic fractions. Bound includes both import
carriers. Each arrival transfers KPNB1 to nuclear Ran-GTP and leaves
free nuclear KPNA1. No extra carrier or RB1 production during transit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_e2f import rb1
from runs.contributions.l08_kpna1 import alpha, target, nuclear, ran_gtp, complexed
from runs.contributions.l08_kpna6 import KeapImport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RbEntry(KeapImport):
    source = (
        "R-HSA-9659820 PMID 8336704 RB1 bipartite nuclear localization "
        "and nuclear accumulation in mammalian cells. Assume an exposed "
        "signal on unmodified RB1. Select KPNA1 as an illustrative "
        "classical adapter without assigning isoform specificity. "
        "Borrow KPNA6 1/(U T) recruitment and passage steps. Reuse "
        "the shared nuclear RB1 pool after Ran-dependent release."
    )


mobile, pair, loaded = (cell.stock(cytosol, name, U) for name in (
    "cytosolic_unmodified_rb1", "kpna1_rb1", "kpnb1_kpna1_rb1"))
parts: tuple[Component, ...] = (
    RbEntry(adapter=alpha, cargo=mobile, pair=pair, beta=target, loaded=loaded,
            ran=ran_gtp, complexed=complexed, inside=nuclear, delivered=rb1),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, pair, loaded)}

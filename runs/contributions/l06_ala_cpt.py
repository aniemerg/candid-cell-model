"""MAR01488 P50416. At matched ER-accessible 9Z,12Z,15Z C18:3
compare stearidonoyl delivery and VLCAD use across carnitine supply.
Net import returns cytosolic CoA and exchanges one acylcarnitine for
one free carnitine. Matrix CPT2 consumes separate matrix CoA.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_alpha_linolenate import ester
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_eicosatriene import ala
from runs.contributions.l10_oleoyl import ReversiblePair, cpt1, carrier, carnitine, cyt_coa, inner
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlphaLinolenoylTransfer(ReversiblePair):
    source = (
        "PMC8066319 carnitine shuttle scheme. Borrow both directions "
        "of l10_oleoyl low-load transfer for the C18 triene as for "
        "CPT2 in l03_alpha_linolenate. Assume no selectivity correction."
    )


outer = cell.stock(cytosol, "alpha_linolenoylcarnitine", U)
parts: tuple[Component, ...] = (
    AlphaLinolenoylTransfer(sites=cpt1, left=ala, cosubstrate=carnitine,
                            right=outer, coproduct=cyt_coa).named("cpt1_alpha_linolenoyl"),
    AlphaLinolenoylTransfer(sites=carrier, left=outer, cosubstrate=inner,
                            right=ester, coproduct=carnitine).named("cact_alpha_linolenoyl"),
    Access(pool=outer).named("outer_alpha_linolenoylcarnitine_access"),
    Access(pool=ester).named("matrix_alpha_linolenoylcarnitine_access"),
)
start: dict[Stock, Quantity] = {outer: 0 * U}

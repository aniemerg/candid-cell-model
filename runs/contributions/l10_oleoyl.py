"""MAR00108. Follow SCD5 cis-9 C18:1 separately from palmitate.

The outer CPT1 exchange alone leaves oleoylcarnitine outside the
matrix. Couple to SLC25A20 antiport and CPT2 (PMC8066319). Free
carnitine plus both ester pools is conserved alongside C16 exchange.
Count acyl-CoA plus free CoA separately per side. Matrix trapping
can now limit CoA available for pyruvate oxidation. No inference of
downstream unsaturated oxidation from transport.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa as cyt_coa
from runs.contributions.l03_bbox1 import carrier, carnitine, coa, cpt1, cpt2, inner
from runs.contributions.l06_scd5 import oleoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class ReversiblePair(Component):
    source = (
        "Use free CPT1A-dominant sites, matrix CPT2 and shared CACT. "
        "Mirror l03_bbox1 dilute 1/(U² T) forward scale and assume "
        "symmetric exchange as in l08_cact_reverse, equal effective "
        "volumes and negligible enzyme occupancy across chain classes."
    )
    sites: Stock = reads_amount(U)
    left: Stock = reads_amount(U)
    cosubstrate: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    coproduct: Stock = reads_amount(U)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    send = cycle(rate=forward * sites * left * cosubstrate,
                 per_cycle=[move(1, left, right), move(1, cosubstrate, coproduct)],
                 publish_extent=True)
    return_flux = cycle(rate=reverse * sites * right * coproduct,
                        per_cycle=[move(1, right, left), move(1, coproduct, cosubstrate)],
                        publish_extent=True)


outer = cell.stock(cytosol, "oleoylcarnitine", U)
ester = cell.stock(matrix, "oleoylcarnitine", U)
acyl = cell.stock(matrix, "oleoyl_coa", U)
parts: tuple[Component, ...] = (
    ReversiblePair(sites=cpt1, left=oleoyl, cosubstrate=carnitine,
                   right=outer, coproduct=cyt_coa).named("cpt1_oleoyl"),
    ReversiblePair(sites=carrier, left=outer, cosubstrate=inner,
                   right=ester, coproduct=carnitine).named("cact_oleoyl"),
    ReversiblePair(sites=cpt2, left=ester, cosubstrate=coa,
                   right=acyl, coproduct=inner).named("cpt2_oleoyl"),
    Access(pool=outer).named("external_oleoylcarnitine_access"),
    Access(pool=ester).named("matrix_oleoylcarnitine_access"),
)
start: dict[Stock, Quantity] = {outer: 0 * U, ester: 0 * U, acyl: 0 * U}

"""MAR02734. Select SLC25A20 for 11Z,14Z,17Z-eicosatrienoyl
exchange (carrier mechanism PMC8066319). Match the n-3 ER product
of l10_eicosatriene. Assume rapid availability on the cytosolic
face of CPT1A. Mouse-GEM MAR02733 supports this loading step as a
model analogue. Restrict to the forward loading pulse with no
CPT1B fraction. Assume reversible CPT2 transfer as in l08_cact_c12.
Specific human rates and isomer preferences remain unknown.

Compare FADS2 product after the same elongation pulse at varying
matrix carnitine. Count C20 across both CoA esters, both carnitine
esters and onward desaturation. Include released cytosolic CoA
and consumed matrix CoA separately. No subsequent oxidation here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import carrier, carnitine, inner, cpt1, cpt2, coa, cyt_coa
from runs.contributions.l08_cact_c12 import AcylPassage
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_eicosatriene import triene
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell


class OuterEster(Component):
    source = "Assume dilute liver CPT1 transfer at the palmitoyl-CoA scale in l03_bbox1."
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * chain * acceptor,
                     per_cycle=[move(1, chain, released), move(1, acceptor, ester)],
                     publish_extent=True)


outer = cell.stock(cytosol, "c20_3_n3_carnitine", U)
imported = cell.stock(matrix, "c20_3_n3_carnitine", U)
acyl = cell.stock(matrix, "c20_3_n3_coa", U)
parts: tuple[Component, ...] = (
    OuterEster(enzyme=cpt1, chain=triene, released=cyt_coa, acceptor=carnitine, ester=outer),
    AcylPassage(channel=carrier, enzyme=cpt2, outer=carnitine, inner=inner,
                ec=outer, em=imported, free=coa, acyl=acyl).named("cact_triene"),
    Access(pool=triene).named("omega_three_triene_access"),
)
start: dict[Stock, Quantity] = {outer: 0 * U, imported: 0 * U, acyl: 0 * U}

"""Q8IZ73, RHEA:42552 and human tRNA mapping PMID 41136621.
Model the cytosolic U31 substrate class only. Five mapped sites
in the position summary do not give abundances or a turnover
ratio. Use one eligible site per molecule, disjoint from the
existing Ile U34 cohort. No inferred change in decoding.

At equal Ile U34, IARS1 and RPUSD2 input vary additional U31.
Compare free enzyme, U34 marking and first-pass isoleucylation.
One occupied state holds one enzyme and one tRNA. Initial, bound
and isomerized RNA sum to the supplied U31 input. No nucleotide
cost. The shared enzyme returns after each isomerization.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_rpusd2 import WobbleIsomerization, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StemIsomerization(WobbleIsomerization):
    source = "RHEA:42552. Assume the same 1/(U T) capture and 1/T turnover as U34."


substrate, occupied, product = (cell.stock(cytosol, name, U) for name in (
    "eligible_cytosolic_trna_u31", "rpusd2_trna_u31", "cytosolic_trna_psi31",
))
parts: tuple[Component, ...] = (
    StemIsomerization(enzyme=active, substrate=substrate, occupied=occupied, product=product),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (substrate, occupied, product)}

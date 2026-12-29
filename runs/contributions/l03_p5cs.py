"""Human mitochondrial P5CS competes with EARS2 for ATP and glutamate.

R03 P54886 row 309776 (IDA), RHEA:14877 forward plus RHEA:19541 in
reverse. UniProt P54886-1 supports a bifunctional catalyst. Count a
completed pair of reactions, omitting transient glutamyl phosphate and
assuming tight coupling. The semialdehyde pool includes cyclized P5C
equivalents without fixing their ratio. Buffer protons.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l03_ears2 import glutamate
from runs.contributions.l10_exchange import adp_m, atp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixGlutamateAccess(Component):
    source = "Assume proportional allocation up to one available pool per T as for matrix ATP."
    available: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocate = share(available, capacity=ceiling * available, grant=proportional)


class P5CSSynthesis(Component):
    source = (
        "R03 GO:0004349 and GO:0004350. In the low-substrate approximation "
        "match direct EARS2 demand at unit catalyst, carrier and NADPH. "
        "This is an illustrative competition scale, omitting feedback."
    )
    active: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    convert = cycle(
        rate=activity * active * amino * atp * reduced,
        per_cycle=[spend(1, amino), spend(1, atp), spend(1, reduced),
                   form(1, product), form(1, adp), form(1, pi), form(1, oxidized)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_aldh18a1", U)
semialdehyde = cell.stock(matrix, "glutamate_semialdehyde_p5c", U)
nadph = cell.stock(matrix, "nadph", U)
nadp = cell.stock(matrix, "nadp", U)
access = MatrixGlutamateAccess(available=glutamate)
p5cs = P5CSSynthesis(active=active, amino=glutamate, product=semialdehyde,
                     atp=atp_m, adp=adp_m, pi=phosphate, reduced=nadph, oxidized=nadp)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced P5CS maturation at 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T lifetime, slow versus charging.")
parts: tuple[Component, ...] = (access, p5cs, supply, loss)
# One reducing equivalent per 1 U glutamate pulse. Compare EARS2 direct
# charging at fixed input with and without P5CS catalytic activity.
start: dict[Stock, Quantity] = {
    active: 1 * U, semialdehyde: 0 * U, nadph: 1 * U, nadp: 0 * U,
}

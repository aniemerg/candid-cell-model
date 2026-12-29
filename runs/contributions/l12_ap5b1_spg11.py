"""PMC3744948, stable approximately equimolar AP-5:SPG11:SPG15.
Vary beta5 with equal mu5 and SPG inputs, no preloaded coat or
partner sets. Compare CIMPR-like retrieval and lysosome recovery.
Use the supplemental pulse in place of matching preassembled
l09_reformation supply. Count beta5 in partner sets, coat, budding
cargo and both reformation and late endosome assemblies, including
existing complex loss. SPG cofactors for retrieval remain implicit
and separate from those committed to reformation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_ap5m1 import partners, coat
from runs.contributions.l09_reformation import machinery
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpatacsinAssembly(Component):
    source = (
        "CPX-5181 and PMID 22022230. Count one beta5 and one zeta "
        "plus sigma5 allotment before existing mu5 completion. Assume "
        "stable commitment of an available coat with one matched "
        "SPG11/15 set, no direct beta5 contact inferred. Borrow "
        "4/(U T) per step at the 0.25 U AP5M1 pulse scale."
    )
    beta: Stock = reads_amount(U)
    complement: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    coat: Stock = reads_amount(U)
    spg: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    encounter = parameter(4 / (U * T), nonnegative=True)
    gather = cycle(rate=encounter * beta * complement,
                   per_cycle=[move(1, beta, partners), spend(1, complement)])
    commit = cycle(rate=encounter * coat * spg,
                   per_cycle=[move(1, coat, ready), spend(1, spg)], publish_extent=True)


beta, complement, spg = (cell.stock(cytosol, name, U) for name in (
    "available_ap5b1", "ap5z1_ap5s1_sets", "spg11_spg15_sets",
))
parts: tuple[Component, ...] = (
    Access(pool=coat).named("ap5_coat_partition"),
    SpatacsinAssembly(beta=beta, complement=complement, partners=partners,
                      coat=coat, spg=spg, ready=machinery),
)
start: dict[Stock, Quantity] = {beta: 0 * U, complement: 0 * U, spg: 0 * U}

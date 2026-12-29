"""A proximal CCDC102B:LRRC45 intermediate at mitotic entry.

Q68D86, PMID 30404835 reports CEP250 recruitment, LRRC45 interaction
and NEK2A phosphorylation associated with CCDC102B displacement.
Track the initially CEP250-localized fraction. Compare early LRRC45
release and HEC1 marking at fixed active NEK2A and varying CCDC102B.
Assume a limiting ordered route with CCDC102B removal before LRRC45
modification on paired linkers. The original free LRRC45 route remains.
Count both joint states once toward each linker and the ternary once
toward active NEK2. One effective phosphate remains on released cargo.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_lrrc45 import linker, nek2, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JointLinkerRelease(Component):
    source = (
        "Assume one CCDC102B per accessible LRRC45 equivalent, 1 T "
        "unit encounters and 2 T residence. Borrow LRRC45 unit ATP "
        "transfer scale and 2/T access. Treat CEP250 as permissive "
        "and neglect phosphatase reset during disassembly."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    pair = cycle(rate=bind * first * second, per_cycle=[move(1, first, joint), spend(1, second)])
    split = cycle(rate=off * joint, per_cycle=[move(1, joint, first), form(1, second)])
    dock = cycle(rate=bind * joint * kinase, per_cycle=[move(1, joint, bound), spend(1, kinase)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, joint), form(1, kinase)])
    mark = cycle(rate=transfer * bound * atp,
                 per_cycle=[move(1, bound, released), form(1, second), form(1, kinase),
                            move(1, atp, adp)], publish_extent=True)


first, joint, bound, released = (cell.stock(cytosol, name, U) for name in (
    "proximal_ccdc102b", "ccdc102b_lrrc45", "nek2_ccdc102b_lrrc45", "released_phospho_ccdc102b",
))
parts: tuple[Component, ...] = (
    JointLinkerRelease(first=first, second=linker, joint=joint, kinase=nek2,
                       bound=bound, released=released, atp=atp_c, adp=adp_c),
    Access(pool=linker).named("proximal_lrrc45_access"),
    Access(pool=joint).named("ccdc102b_pair_access"),
    Access(pool=bound).named("ccdc102b_bound_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (first, joint, bound, released)}

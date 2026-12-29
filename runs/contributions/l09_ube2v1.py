"""R-HSA-9640480, PMID 10089880. Borrow yeast Ubc13/variant
K63 linkage chemistry for cytosolic human UBE2N:UBE2V1. Distinct
from nuclear UBE2V2. Model the first unanchored linkage. One Ub
arrives on UBA1 and one free acceptor associates noncovalently.
Do not substitute free diubiquitin for an aggregate-bound chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_per2 import E2Exchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import enzyme, loaded
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class K63Pairing(Component):
    source = (
        "Assume donor-first loading, reversible acceptor capture "
        "at 1/(U T) with 2 T residence and 1/T linkage as for "
        "nuclear UBC13. Preassembled pair released intact."
    )
    donor: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    both: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * donor * acceptor,
                 per_cycle=[move(1, donor, both), spend(1, acceptor)])
    escape = cycle(rate=off * both, per_cycle=[move(1, both, donor), form(1, acceptor)])
    link = cycle(rate=transfer * both, per_cycle=[move(1, both, idle), form(1, chain)])


idle, charged, bound, chain = (
    cell.stock(cytosol, name, U) for name in
    ("ube2n_ube2v1", "ub_ube2n_ube2v1", "ub_ube2n_ube2v1_acceptor", "free_k63_diub")
)
parts: tuple[Component, ...] = (
    E2Exchange(donor=loaded, acceptor=idle, released=enzyme, loaded=charged).named("charge_ube2n_v1"),
    K63Pairing(donor=charged, acceptor=ubiquitin, both=bound, idle=idle, chain=chain),
    Access(pool=idle).named("ube2n_v1_access"),
    Access(pool=bound).named("ube2n_v1_acceptor_access"),
    synthesis(idle, 0 * U / T, source="Optional preassembled heterodimer pulse."),
    degradation(idle, 0.05 / T, source="Borrow 20 T lifetime of nuclear UBC13 pair."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (idle, charged, bound, chain)}

"""Gate arrival of the existing post-COPII surface protein cohort.

Track reversible availability of SNARE sets over a short pulse. BET1 +
Q assembly + complete sets is invariant. Reuse the delivery record in
l11_copii so cargo remains in its outbound stock until granted passage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_copii import outbound
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlySecretorySnares(Component):
    source = (
        "O15155 row 870966 (IBA). PMID 11035026 purified mammalian "
        "SNAREs: cooperative syntaxin 5, membrin and BET1 assembly before "
        "SEC22B engagement. Pool one syntaxin 5 plus one membrin as one "
        "partner set. Model available combinations rather than individual "
        "fusion events. Mean 1 T encounter at unit inputs and 4 T residence "
        "favor assembled sets. Effective reversal includes disassembly and "
        "retrieval, with local energy costs unresolved."
    )
    bet1: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    q: Stock = reads_amount(U)
    sec22b: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    prime = cycle(
        rate=assembly * bet1 * partners,
        per_cycle=[spend(1, bet1), spend(1, partners), form(1, q)],
    )
    dissociate = cycle(
        rate=release * q, per_cycle=[spend(1, q), form(1, bet1), form(1, partners)],
    )
    pair = cycle(
        rate=assembly * q * sec22b,
        per_cycle=[spend(1, q), spend(1, sec22b), form(1, complete)],
    )
    unpair = cycle(
        rate=release * complete,
        per_cycle=[spend(1, complete), form(1, q), form(1, sec22b)],
    )


class GolgiEntry(Component):
    source = (
        "Hypothesize this cohort depends on BET1. At 0.5 U complete "
        "capacity match l11_copii transit of 0.8/T. Assume rapid reuse "
        "within competent sets. Other cargoes retain their own transit."
    )
    sets: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    throughput = parameter(1.6 / (U * T), nonnegative=True)
    access = share(cargo, capacity=throughput * sets * cargo, grant=proportional)


free = cell.stock(cytosol, "available_bet1", U)
partners = cell.stock(cytosol, "available_stx5_gosr2", U)
q = cell.stock(cytosol, "early_secretory_q_set", U)
sec22b = cell.stock(cytosol, "available_sec22b", U)
complete = cell.stock(cytosol, "bet1_complete_sets", U)
assembly = EarlySecretorySnares(bet1=free, partners=partners, q=q, sec22b=sec22b, complete=complete)
arrival = GolgiEntry(sets=complete, cargo=outbound)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


# Unpairing here and tethered fusion in l11_copi_cis_tether both draw on complete sets.
parts: tuple[Component, ...] = (assembly, arrival,
    SharedDraw(pool=q).named("cytosol_early_secretory_q_set_shared_draw"),
    SharedDraw(pool=complete).named("cytosol_bet1_complete_sets_shared_draw"))
# Synthetic synchronized assembly from one equivalent of each partner.
start: dict[Stock, Quantity] = {free: 1 * U, partners: 1 * U, q: 0 * U, sec22b: 1 * U, complete: 0 * U}

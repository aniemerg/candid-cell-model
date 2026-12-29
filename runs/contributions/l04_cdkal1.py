"""Route a lysine tRNA cohort through KEOPS and CDKAL1.

Q5VV42 GO:0035598 (IEA, RHEA:37075) gives the two-SAM balance.
Human tRNA decoding simulations (PMID 35119848) motivate resolving
ms2t6A separately. Track available modified tRNA, without making
methylthiolation obligatory for decoding or predicting translation errors.
Reuse cytosolic KEOPS with its existing donor and reaction, distinct from
initiator substrate. Represent ER-associated activity on the cytosolic
side. Assume rapid SAM exchange, buffered reductant and implicit Fe-S
maintenance. Pool radical products with ELP3. One sulfur equivalent is
retired per event. No regeneration within this pulse.

Assume 0.1 U substrate, matching the illustrative ELP3 cohort size.
At 0.25 U enzyme, 4 U SAM and 1 U sulfur, the effective rate is 1/T
before donor competition. First-order SAM dependence assumes one slow
encounter with a second rapid transfer. Active enzyme renews over 10 T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_elp3 as radical, l05_keops as k, l07_kmt2a as pool
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TCAllocation(Component):
    source = "Assume two TC-AMP pools per T available across KEOPS clients."
    donor: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(donor, capacity=ceiling * donor, grant=proportional)


class Methylthiolation(Component):
    source = "Q5VV42. Transfer sulfur and a methyl group while retaining CDKAL1."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    sulfur: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    met: Stock = reads_amount(U)
    deoxy: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * substrate * sulfur * sam,
        per_cycle=[
            spend(1, substrate), spend(1, sulfur), spend(2, sam), form(1, product),
            form(1, sah), form(1, met), form(1, deoxy),
        ],
        publish_extent=True,
    )


lys = cell.stock(cytosol, "lys_a37_trna", U)
t6a = cell.stock(cytosol, "lys_t6a_trna", U)
modified = cell.stock(cytosol, "lys_ms2t6a_trna", U)
sulfur = cell.stock(cytosol, "cdkal1_donatable_sulfur", U)
active = cell.stock(cytosol, "active_cdkal1", U)
prime = k.Transfer(
    active=k.active, donor=k.donor, substrate=lys, modified=t6a, released=k.released,
).named("lys_keops")
reaction = Methylthiolation(
    enzyme=active, substrate=t6a, product=modified, sulfur=sulfur,
    sam=pool.sam, sah=pool.sah, met=radical.met, deoxy=radical.deoxy,
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    TCAllocation(donor=k.donor), prime, reaction,
    synthesis(active, 0.025 * U / T, source="Effective supply including Fe-S installation."),
    degradation(active, 0.1 / T, source="Assumed loss of active CDKAL1."),
    SharedDraw(pool=modified).named("cytosol_lys_ms2t6a_trna_shared_draw"),
)
start: dict[Stock, Quantity] = {lys: 0.1 * U, t6a: 0 * U, modified: 0 * U, sulfur: 1 * U, active: 0.25 * U}

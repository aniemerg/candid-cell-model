"""Compare MINPP1-fed transport with and without SLC37A1.

Use the G6PC1-absent context, varying lumenal phosphate at fixed
cytosolic G6P. Follow H6PD and cytosolic pentose entry. One G6P moves
against one Pi per exchange, leaving each side's phosphate count intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p as lumen
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalPiAccess(Component):
    source = "One 2/T ceiling for SLC37A1 and SLC37A2 on the same ER face."
    luminal_pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(luminal_pi, capacity=ceiling * luminal_pi, grant=proportional)


class PhosphateExchange(Component):
    source = (
        "P57057 RHEA:71535. PMID 21949678 reconstituted proteoliposome "
        "G6P/Pi exchange, no functional coupling to G6Pase-alpha. "
        "Shared ER access to H6PD is an assumption. Omit Pi/Pi exchange "
        "without tracer resolution. Assume equal reference volumes, "
        "symmetric dilute exchange matching G6PT at unit inputs and "
        "proportional lumenal Pi access above two pools/T."
    )
    carrier: Stock = reads_amount(U)
    inner: Stock = reads_amount(U)
    outer: Stock = reads_amount(U)
    luminal_pi: Stock = reads_amount(U)
    cytosolic_pi: Stock = reads_amount(U)
    transport = parameter(1 / (U * U * T), nonnegative=True)
    uptake = cycle(rate=transport * carrier * outer * luminal_pi,
                   per_cycle=[move(1, outer, inner), move(1, luminal_pi, cytosolic_pi)],
                   publish_extent=True)
    export = cycle(rate=transport * carrier * inner * cytosolic_pi,
                   per_cycle=[move(1, inner, outer), move(1, cytosolic_pi, luminal_pi)],
                   publish_extent=True)


active = cell.stock(cytosol, "er_active_slc37a1", U)
route = PhosphateExchange(carrier=active, inner=lumen, outer=g6p, luminal_pi=pi, cytosolic_pi=phosphate_c)
supply = synthesis(active, 0 * U / T, source="Optional ER cohort with no replenishment.")
loss = degradation(active, 0.1 / T, source="Borrow G6PT mean lifetime of 10 T.")
parts: tuple[Component, ...] = (LuminalPiAccess(luminal_pi=pi), route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}

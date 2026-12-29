"""Compare IP3 and mDia1-dependent actin growth as PLCD1 partitions
a finite ARHGAP6 pulse. Count one of each protein in the complex.
Transfer each RhoA-bound GTP to GDP plus phosphate. Each cleavage
returns one DAG and one IP3. Basal PLCD1 remains in l10_plcd1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arhgap18 import signal, membrane, phosphate_c
from runs.contributions.l10_plcd1 import active, reaction, calcium, pip2, ip3, dag
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DualGap(Component):
    source = (
        "O43182-4, PMIDs 10699171 and 18434237. Human ARHGAP6 "
        "stimulates PLCD1 activity and Ca response, with association "
        "in transfected COS-7 cells. Assume 1:1 complexes, twice the "
        "maximal rate and half the Ca midpoint, without converting "
        "whole-cell fold changes into enzymatic constants. Assume "
        "exclusion of RhoA and TRPC4 interactions during occupancy, "
        "1 T unit encounter, 2 T residence and l02_arhgap18 GAP scale."
    )
    gap: Stock = reads_amount(U)
    plc: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    gaps = share(gap, capacity=limit * gap, grant=proportional)
    enzymes = share(plc, capacity=limit * plc, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    relative = parameter(0.5, within=(0.01, 10))
    bind = cycle(rate=capture * gap * plc, per_cycle=[move(1, plc, bound), spend(1, gap)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, plc), form(1, gap)])
    reset = cycle(rate=catalytic * gap * rho,
                  per_cycle=[move(1, rho, resting), form(1, pi)], publish_extent=True)
    cleave = cycle(rate=gain * reaction.activity * bound * lipid * ca / (relative * reaction.midpoint + ca),
                   per_cycle=[spend(1, lipid), form(1, head), form(1, backbone)], publish_extent=True)


gap = cell.stock(cytosol, "active_arhgap6_4", U)
bound = cell.stock(cytosol, "arhgap6_plcd1", U)
parts: tuple[Component, ...] = (
    DualGap(gap=gap, plc=active, bound=bound, ca=calcium, lipid=pip2, head=ip3,
            backbone=dag, rho=signal, resting=membrane, pi=phosphate_c),
    synthesis(gap, 0 * U / T, source="Optional ARHGAP6 isoform 4 cohort."),
    degradation(gap, 0.1 / T, source="Borrow free PLCD1 lifetime, protect complex."),
)
start: dict[Stock, Quantity] = {gap: 0 * U, bound: 0 * U}

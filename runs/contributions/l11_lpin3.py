"""ER lipid composition modulates LPIN3 alongside LPIN2.

At fixed dioleoyl PA and Mg compare CEPT1 flux across PE pulses.
Track DAG backbones and phosphate released. PE affects rate without
being consumed. Match the LPIN2 chain-pooling convention.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_gpat3 import pa
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_pigg import dag, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LipinThree(Component):
    source = (
        "Q9BQK8 RHEA:27429 PMC5733587 lipin 3 activity doubled with "
        "30 mol% PE in PC/PA liposomes. Approximate cytosolic-face PE "
        "using luminal ER PE under rapid scrambling. Assume 1 U PE "
        "represents that composition at fixed total membrane and gain "
        "saturates at threefold. Borrow LPIN2 basal activity, 1 U Mg "
        "midpoint and assume 2/T PA allocation. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    magnesium: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    pe: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=limit * substrate, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    _gain = 1 + 2 * pe / (1 * U + pe)
    convert = cycle(rate=activity * enzyme * substrate * _gain * magnesium / (1 * U + magnesium),
                    per_cycle=[move(1, substrate, product), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "er_associated_lpin3", U)
parts: tuple[Component, ...] = (
    LipinThree(enzyme=active, magnesium=mg_in, substrate=pa, product=dag, pi=phosphate_c, pe=donor),
    synthesis(active, 0 * U / T, source="Optional membrane-associated fraction, excluding nuclear pool."),
    degradation(active, 0.05 / T, source="Borrow LPIN2 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

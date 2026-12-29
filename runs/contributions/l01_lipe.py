"""Specialize the optional PNPLA2 cohort to sn-1 oleoyl, sn-2 and sn-3 palmitoyl.

Each downstream DAG releases one more palmitate for ACSL1. The remaining
1-monooleoylglycerol joins the EPHX2 product assuming rapid ER-droplet
access. Include EPHX2 influx in the glycerol backbone balance. Only the
second LIPE reaction liberates free glycerol and oleate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ephx2 import mono
from runs.contributions.l05_pnpla2 import dag, palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NeutralLipidHydrolysis(Component):
    source = (
        "Q05469 rows 371298 and 371304. UniProt Q05469 PMID 19800417 "
        "supports preferential DAG and sn-3 hydrolysis. Assume competing "
        "access to one active LIPE cohort, with illustrative twofold DAG "
        "weight, 1 U MAG half-saturation and 1/T maximum turnover. "
        "Water implicit. Other lipases and substrates are unresolved."
    )
    enzyme: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    unsaturated: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    weight = parameter(2, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capacity = turnover * enzyme / (1 * U + weight * di + single)
    first = cycle(rate=capacity * weight * di,
                  per_cycle=[spend(1, di), form(1, single), form(1, saturated)], publish_extent=True)
    second = cycle(rate=capacity * single,
                   per_cycle=[spend(1, single), form(1, backbone), form(1, unsaturated)], publish_extent=True)


active = cell.stock(cytosol, "active_lipe", U)
oleate = cell.stock(cytosol, "oleate", U)
glycerol = cell.stock(cytosol, "glycerol", U)
reaction = NeutralLipidHydrolysis(enzyme=active, di=dag, single=mono, saturated=palmitate,
                                  unsaturated=oleate, backbone=glycerol)
supply = synthesis(active, 0.1 * U / T, source="Assume active delivery balancing 1 U LIPE.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime from PNPLA2.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, oleate: 0 * U, glycerol: 0 * U}

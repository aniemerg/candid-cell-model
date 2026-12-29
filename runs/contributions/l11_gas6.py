"""A local GAS6 pulse meets exposed PS after Golgi processing.
Count one occupied PS in the lipid balance and one GAS6 per site.
Compare ATP11A flipping before and after secretion, at equal calcium.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_atp11a import outer_ps
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlaProcessing(Component):
    source = (
        "R-HSA-163809 and R-HSA-163843. Assume soluble carboxylated pro-GAS6 "
        "uses bulk COPII and obligatory Golgi FURIN processing by analogy "
        "to factor IX (PMID 8473289). Borrow pro-BGLAP encounter and "
        "1 T single-cut time, buffered water. Assume 2 T secretion delay."
    )
    pro: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=encounter * enzyme * pro, per_cycle=[move(1, pro, held), spend(1, enzyme)])
    cut = cycle(rate=cleavage * held, per_cycle=[move(1, held, mature), form(1, enzyme), form(1, peptide)],
                publish_extent=True)


class Gas6Occupancy(Component):
    source = (
        "Nakano et al., JBC 1997, PII S0021925819897685, calcium and "
        "Gla-dependent PS binding. Assume buffered extracellular calcium "
        "and one limiting exposed PS per site unavailable to flippases "
        "while occupied. Assume half occupancy at 1 U free GAS6 and "
        "2 T mean residence comparable to secretion."
    )
    ligand: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * ligand * lipid,
                 per_cycle=[move(1, ligand, occupied), spend(1, lipid)], publish_extent=True)
    leave = cycle(rate=release * occupied, per_cycle=[move(1, occupied, ligand), form(1, lipid)])


er, loaded, outbound, pro, held, mature, peptide, outside, occupied = states = tuple(
    cell.stock(cytosol, "gla_gas6_" + label, U) for label in (
        "er_pro", "copii", "outbound", "golgi_pro", "furin_bound", "mature", "propeptide",
        "outside", "on_ps",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=pro).named("gas6_exit"),
    GlaProcessing(pro=pro, enzyme=furin, held=held, mature=mature, peptide=peptide),
    SurfaceDelivery(arrived=mature, exposed=outside).named("gas6_secretion"),
    Gas6Occupancy(ligand=outside, lipid=outer_ps, occupied=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

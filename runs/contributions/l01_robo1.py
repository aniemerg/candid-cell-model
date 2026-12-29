"""SLIT2 recruitment of a finite ROBO1–SRGAP1 signaling cohort.

Q9Y6N7, Reactome R-HSA-373715. PMID 11672528 reports Robo association
with srGAPs and reduced CDC42 activity in a neuronal context. Model
the recruited SRGAP1 increment only. Compare free CDC42-GTP and
PAK-dependent shootin1 marking with varied SLIT2 under fixed exchange.
Both receptor complexes carry ligand. The ternary retains one GAP,
protected from free turnover. Keep the l11_fgd5 buffered nucleotide
convention and include every effector-bound CDC42 in the total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_fgd5 import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RoboRecruitment(Component):
    source = (
        "Assume one external ligand per receptor unit with permissive "
        "heparan sulfate, then one SRGAP1 per occupied unit. Borrow "
        "PAR capture and 2 T residence scales for each step. Match "
        "basal CDC42 reset at 1 U recruited GAP under dilute substrate."
    )
    ligand: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=bind * receptor * ligand,
                    per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    escape = cycle(rate=release * occupied,
                   per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    recruit = cycle(rate=bind * occupied * gap,
                    per_cycle=[move(1, occupied, active), spend(1, gap)])
    depart = cycle(rate=release * active,
                   per_cycle=[move(1, active, occupied), form(1, gap)])
    reset = flow(source=on, target=off, rate=activity * active * on, publish_total=True)


ligand, receptor, occupied, gap, active = (cell.stock(cytosol, name, U) for name in
    ("outside_slit2", "surface_robo1", "slit2_robo1", "mobile_srgap1", "slit2_robo1_srgap1"))
parts: tuple[Component, ...] = (
    RoboRecruitment(ligand=ligand, receptor=receptor, occupied=occupied, gap=gap,
                    active=active, on=gtp, off=gdp),
    Access(pool=gap).named("srgap1_access"),
    Access(pool=occupied).named("slit2_robo1_access"),
    # l09_usp33_robo1 tags free surface ROBO1 beside SLIT2 capture. One policy, published here.
    Access(pool=receptor).named("surface_robo1_access"),
    synthesis(gap, 0 * U / T, source="Optional neuronal adapter pulse."),
    degradation(gap, 0.1 / T, source="Match free FGD5 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, receptor, occupied, gap, active)}

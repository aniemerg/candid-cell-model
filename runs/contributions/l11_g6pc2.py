"""Islet-like substrate partition without the hepatic G6PC1 cohort.

Compare G6PT exchange and H6PD oxidation at fixed cytosolic G6P,
lumenal phosphate and varied G6PC2 pulses. Product glucose can return
to ADPGK. Count one glucose and one Pi per G6P hydrolyzed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_minpp1 import pi
from runs.contributions.l10_adpgk import g6p, glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IsletHydrolysis(Component):
    source = (
        "Q9NQR9 RHEA:16689. PMID 14722102 heterologous islet enzyme "
        "G6P Km 0.45 mM, UniProt assay pH 6.5. Borrow l11_g6pc1 local "
        "1 mM/U mapping, G6P allocation and 1/T turnover to compare "
        "midpoints alone. Avoid converting mass-specific activity into "
        "intrinsic turnover. Buffer water, no glucose exit assumed."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    half = parameter(0.45 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    remove = cycle(rate=turnover * enzyme * substrate / (half + substrate),
                   per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True)


active = cell.stock(cytosol, "er_active_g6pc2", U)
route = IsletHydrolysis(enzyme=active, substrate=g6p, product=glucose, phosphate=pi)
supply = synthesis(active, 0 * U / T, source="Optional islet enzyme cohort.")
loss = degradation(active, 0.1 / T, source="Borrow G6PC1 assumed 10 T residence.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U}

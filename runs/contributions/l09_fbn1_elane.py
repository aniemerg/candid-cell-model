"""R-HSA-2514823. PMID 8076699 reports neutrophil elastase
disruption of isolated fetal bovine skin microfibrils. Borrow this
qualitative susceptibility for the human extracellular cohort. Treat
mature extracellular enzyme as an optional neighboring-cell input.
Compare the fraction of fibrillin captured by MMP2 with the
same exposed sites and increasing competition from elastase.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fbn1_cut import MicrofibrilDisruption, sites, disrupted
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


active = cell.stock(cytosol, "matrix_active_elane", U)
held = cell.stock(cytosol, "matrix_elane_fibrillin1_sites", U)
# Match the existing MMP comparison at 1/(U T) and 0.2/T without
# inferring relative kinetics. Count held as one site and one enzyme.
parts: tuple[Component, ...] = (
    MicrofibrilDisruption(free=active, substrate=sites, held=held,
                          product=disrupted).named("fbn1_elane"),
    Access(pool=active).named("matrix_elane_access"),
    synthesis(active, 0 * U / T, source="Boundary input of mature enzyme only."),
    degradation(active, 0.05 / T, source="Borrow extracellular MMP12 mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, held: 0 * U}

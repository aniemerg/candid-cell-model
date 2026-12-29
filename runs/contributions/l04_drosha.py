"""PMID 26027739. Reconstituted human Microprocessor contains one
DROSHA and two DGCR8 molecules. Count DGCR8 as preformed competent
dimers with heme permissive. Assembly replaces effective supply in
l04_lin28b. Initial free stocks give 0.1 U/T assembly to balance
existing assembled loss. All rates illustrative.

Vary dimer supply and follow let-7 and MIR9-3 cropping after renewal.
Each assembled complex contributes one DROSHA and two DGCR8 to total
protein, including loss of all three on retirement.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_lin28b import processor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class MicroprocessorAssembly(Component):
    source = "Assume stable capture at 1/(U T) on the same scale as pri-let-7 encounter."
    nuclease: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=binding * nuclease * dimer,
                     per_cycle=[move(1, nuclease, active), spend(1, dimer)], publish_extent=True)


drosha = cell.stock(nucleus, "free_drosha", U)
dgcr8 = cell.stock(nucleus, "competent_dgcr8_dimer", U)
parts: tuple[Component, ...] = (
    MicroprocessorAssembly(nuclease=drosha, dimer=dgcr8, active=processor),
    Access(pool=drosha).named("drosha_access"),
    Access(pool=dgcr8).named("dgcr8_dimer_access"),
    synthesis(drosha, 0.125 * U / T, source="Balance assembly and free turnover at 0.25 U."),
    synthesis(dgcr8, 0.14 * U / T, source="Balance assembly and loss at 0.4 U dimer."),
    degradation(drosha, 0.1 / T, source="Borrow assembled lifetime of 10 T."),
    degradation(dgcr8, 0.1 / T, source="Borrow assembled lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {drosha: 0.25 * U, dgcr8: 0.4 * U}

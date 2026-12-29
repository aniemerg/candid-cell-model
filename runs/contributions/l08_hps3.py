"""HPS3 availability controls productive contacts after tubule formation.

Q969F9 rows 595116-18 (IPI) and CPX-5044 row 468 (inferred 1:1:1).
PMID 26008744 found fewer and shorter tubule contacts in BLOC-2-deficient
melanocytes. Model reduced delivery, leaving the upstream BLOC-1 decision
unchanged. Do not equate a contact with measured fusion or cargo quantity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_bloc1 import directed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BlocAssembly(Component):
    source = (
        "Treat HPS5 and HPS6 as paired opportunities. Assembly order and "
        "rates unknown. Assume reversible HPS3 recruitment over a short "
        "closed pulse. Existing directed membrane waits for contact without "
        "consuming BLOC-2. Alternative recycling destinations unresolved."
    )
    hps3: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    carriers: Stock = reads_amount(U)
    # At unit totals half occupancy solves 1*(1-x)^2 = 0.5*x. Assume
    # 20% of the 1/T original transit hazard persists without BLOC-2.
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    contact = parameter(1.6 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * hps3 * partners,
                     per_cycle=[spend(1, hps3), spend(1, partners), form(1, assembled)])
    split = cycle(rate=release * assembled,
                  per_cycle=[spend(1, assembled), form(1, hps3), form(1, partners)])
    access = share(carriers, capacity=(basal + contact * assembled) * carriers, grant=proportional)


hps3 = cell.stock(cytosol, "available_hps3", U)
partners = cell.stock(cytosol, "paired_hps5_hps6", U)
bloc2 = cell.stock(cytosol, "assembled_bloc2", U)
assembly = BlocAssembly(hps3=hps3, partners=partners, assembled=bloc2, carriers=directed)
parts: tuple[Component, ...] = (assembly,)
# Add HPS3 and paired sites alongside the BLOC-1 pulse with filament.
# Free HPS3 + BLOC-2 and paired sites + BLOC-2 are separately conserved.
start: dict[Stock, Quantity] = {hps3: 0 * U, partners: 0 * U, bloc2: 0 * U}

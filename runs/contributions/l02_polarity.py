"""Competition for one optional cohort of PAR3 scaffold equivalents.

CPX-6194 Description, GO:0070160, ECO:0005546 (paralogy). All roster
multiplicities are unknown. Count functional partner sets, not molecular
stoichiometry. Cytosol indexes both mobile and membrane-associated pools.
No junction or partner cohort is added at baseline. Assume stable proteins
during redistribution. Measure recruitment only, without kinase activity.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ScaffoldPartition(Component):
    source = (
        "PMC5548744, endothelial and epithelial junction studies support "
        "Par3/AmotL2/cadherin association with actin organization. Model "
        "a distinct cortical association competing with the CPX-6194 route. "
        "Use filament amount as proxy for cortical docking opportunities, "
        "without direct PAR3-actin binding or filament consumption. Mutual "
        "exclusion is assumed. At unit inputs both routes have the same "
        "assumed 1/T association and 0.5/T departure to isolate partition."
    )
    mobile: Stock = reads_amount(U)
    tracks: Stock = reads_amount(U)
    cortical: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    dock = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * T), nonnegative=True)
    undock = parameter(0.5 / T, nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    associate = cycle(rate=dock * tracks * mobile,
                      per_cycle=[spend(1, mobile), form(1, cortical)])
    detach = cycle(rate=undock * cortical, per_cycle=[spend(1, cortical), form(1, mobile)])
    assemble = cycle(rate=recruit * partners * mobile,
                     per_cycle=[spend(1, partners), spend(1, mobile), form(1, junction)])
    release = cycle(rate=leave * junction,
                    per_cycle=[spend(1, junction), form(1, partners), form(1, mobile)])


par3 = cell.stock(cytosol, "mobile_pard3", U)
cortex = cell.stock(cytosol, "cortical_pard3", U)
partners = cell.stock(cytosol, "junction_ready_pard6g_prkci", U)
junction = cell.stock(cytosol, "junction_par_6194", U)
partition = ScaffoldPartition(mobile=par3, tracks=filament, cortical=cortex,
                              partners=partners, junction=junction)
parts: tuple[Component, ...] = (
    partition,
    # The cortical cohort gained a second consumer: l01b_pard3_tiam1 holds
    # membrane TIAM1 on cortical PAR3 (PMID 15723052). The ceiling is
    # declared once here in the owner's file so departure and that capture
    # share the pool.
    Access(pool=cortex).named("cortical_pard3_access"),
)
start: dict[Stock, Quantity] = {par3: 0 * U, cortex: 0 * U, partners: 0 * U, junction: 0 * U}

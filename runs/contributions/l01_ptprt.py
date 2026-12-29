"""Trace a membrane-localized pY88 paxillin pulse into the common
mobile pool. Compare parvin docking and PTK6 substrate supply at equal
tracer input. Count both new states toward PXN, the bound state toward
PTPRT, and one phosphate per input tracer until hydrolysis.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l01_parva_pxn import pxn
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PaxillinReset(Component):
    source = (
        "O14522 RHEA:10684. PMID 20133777 identifies paxillin pY88 as "
        "a PTPRT substrate. Track a membrane-retained cohort with Y31 "
        "and Y118 initially unmodified. Assume handoff to mobile PXN "
        "after hydrolysis as a limiting case. No claim of intrinsic "
        "Y88-dependent parvin affinity. Buffer water. Assume 1 T enzyme "
        "encounter at unit amounts as for PTK6, equal unit escape and "
        "hydrolysis hazards and twice unit throughput ceilings."
    )
    phosphatase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(phosphatase, capacity=limit * phosphatase, grant=proportional)
    exits = share(complex_pool, capacity=limit * complex_pool, grant=proportional)
    bind = cycle(rate=binding * phosphatase * substrate,
                 per_cycle=[spend(1, phosphatase), move(1, substrate, complex_pool)])
    abort = cycle(rate=escape * complex_pool,
                  per_cycle=[form(1, phosphatase), move(1, complex_pool, substrate)])
    clear = cycle(rate=activity * complex_pool,
                  per_cycle=[form(1, phosphatase), move(1, complex_pool, mobile), form(1, pi)],
                  publish_extent=True)


active = cell.stock(cytosol, "membrane_active_ptprt", U)
substrate = cell.stock(cytosol, "membrane_pxn_py88", U)
bound = cell.stock(cytosol, "ptprt_pxn_py88", U)
parts: tuple[Component, ...] = (
    # l01_ptpn12_pxn clears the same tracer with a second phosphatase.
    Access(pool=substrate).named("membrane_pxn_py88_access"),
    PaxillinReset(phosphatase=active, substrate=substrate, complex_pool=bound,
                  mobile=pxn, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional active membrane phosphatase pulse."),
    degradation(active, 0.1 / T, source="Assume ten free catalytic intervals."),
)
start: dict[Stock, Quantity] = {active: 0 * U, substrate: 0 * U, bound: 0 * U}

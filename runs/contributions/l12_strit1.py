"""P0DN84, PMIDs 33581112 and 36523160. Monomeric DWORF
competes with PLN for SERCA2. Compare SR refill and ATP demand
at fixed total SERCA2a with PLN present or absent. Count the
complex once in both pump and DWORF totals. Only unmarked pumps
are eligible and bound proteins are protected during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_serca import CalciumRecovery, serca, monomer, calcium, stored, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DworfAssociation(Component):
    source = (
        "Borrow TMEM64 encounter 1/(U T) and release 1/T. "
        "Approximate competition by 1 U PLN half-inhibition of "
        "association without explicit PLN depletion."
    )
    regulator: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * regulator * pump * (1 * U) / (1 * U + inhibitor),
                 per_cycle=[move(1, pump, complex_pool), spend(1, regulator)])
    detach = cycle(rate=off * complex_pool,
                   per_cycle=[move(1, complex_pool, pump), form(1, regulator)])


class DworfRecovery(CalciumRecovery):
    source = (
        "doi:10.7554/eLife.65545, reconstituted SERCA maximal "
        "activity 4.1 to 6.9 micromol/min/mg. Transfer the 1.7-fold "
        "ratio only to cardiac bound pump, giving 0.68/(U T). "
        "Assume no residual PLN shift, unchanged intrinsic calcium "
        "midpoint and two cytosolic Ca stored per ATP hydrolyzed."
    )


free = cell.stock(cytosol, "sr_dworf_monomer", U)
bound = cell.stock(cytosol, "sr_dworf_serca2a", U)
parts: tuple[Component, ...] = (
    DworfAssociation(regulator=free, pump=serca, inhibitor=monomer, complex_pool=bound),
    DworfRecovery(active=bound, inhibitor=monomer, free=calcium, stored=stored,
                  atp=atp_c, adp=adp_c, pi=phosphate_c, turnover=0.68 / (U * T), shift=0),
    Access(pool=free).named("dworf_access"),
    synthesis(free, 0 * U / T, source="Optional SR DWORF supply."),
    degradation(free, 0.02 / T, source="Borrow 50 T mean free SERCA lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

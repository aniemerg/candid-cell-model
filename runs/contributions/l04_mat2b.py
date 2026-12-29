"""R-HSA-5603114. Transfer the 2:1 human MAT2A:MAT2B complex
to the existing nuclear MAT2A cohort with rapid solute exchange.
doi:10.1021/acs.biochem.1c00672 reports two active sites per
dimer, ~4 nM binding and stabilization in purified assays.
Prefer that matched kinetic comparison over an assumed change
in SAM sensitivity. Retain activity per site and protect bound
sites from free loss. No conversion of nM to model units.

Compare at fixed initial MAT2A and varying MAT2B pulse. Track
free sites plus twice complex against import and free loss.
Each SAM made uses one methionine and ATP, releasing Pi and PPi.
K and Mg buffered. Follow competition for methionine with MARS1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l10_mat2a as m
from runs.nuclear_inventory import cell, nucleus


class MatStabilization(Component):
    source = "Assume unit encounter per preassembled dimer and 10 T residence. Conserve regulator."
    sites: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    join = cycle(rate=on * (sites / 2) * beta,
                 per_cycle=[spend(2, sites), spend(1, beta), form(1, bound)])
    leave = cycle(rate=off * bound,
                  per_cycle=[spend(1, bound), form(2, sites), form(1, beta)])


beta = cell.stock(nucleus, "available_mat2b", U)
bound = cell.stock(nucleus, "mat2a_dimer_mat2b", U)
parts: tuple[Component, ...] = (
    m.Access(pool=m.active).named("mat2a_free_access"),
    MatStabilization(sites=m.active, beta=beta, bound=bound),
    m.NuclearMethionineActivation(sites=bound, met=m.met, atp=m.atp_c, sam=m.sam,
                                  pi=m.phosphate_c, ppi=m.ppi, turnover=2 / T).named("mat2ab_output"),
)
start: dict[Stock, Quantity] = {beta: 0 * U, bound: 0 * U}

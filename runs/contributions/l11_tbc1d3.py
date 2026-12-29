"""Optional EGF-responsive membrane pulse competing with AP2 for Rab5A.

Vary TBC1D3 with a fixed permissive membrane input. Compare GAPVD1
uncoating and MCC maturation. Docked holds one adaptor, scaffold and
ARF6-GTP. Each activation transfers one patch and one loaded Rab5 to
the early cohort whose subsequent Rab fate remains implicit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_arap2 import active
from runs.contributions.l08_mcc import early
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gapvd1 import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class IndirectRab5(Component):
    source = (
        "R-HSA-8854222 describes indirect association through GGA3 and "
        "Rabaptin5-Rabex5. PMID 18199687 supports an ARF6-dependent "
        "TBC1D3 scaffold with no RabGAP activity. Assume stable GGA3 "
        "and TBC1D3, one copy each per surface site, rapid arrival of "
        "active Rabex5-Rabaptin5 and one exchange per patch. Borrow "
        "GAPVD1 unit-input 1 T binding and exchange, 2 T residence, "
        "and allow two Rab5 demands. EPI64 allocates free ARF6."
    )
    arf: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    gef: Stock = reads_amount(U)
    patch: Stock = reads_amount(U)
    rab: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(rab, capacity=ceiling * rab, grant=proportional)
    bind = cycle(rate=association * arf * scaffold * adaptor,
                 per_cycle=[move(1, arf, docked), spend(1, scaffold), spend(1, adaptor)])
    detach = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, arf), form(1, scaffold), form(1, adaptor)])
    activate = cycle(rate=exchange * docked * gef * patch * rab * gtp,
                     per_cycle=[move(1, patch, early), spend(1, rab), move(1, gtp, gdp)],
                     publish_extent=True)


scaffold = cell.stock(cytosol, "available_tbc1d3", U)
adaptor = cell.stock(cytosol, "available_gga3", U)
docked = cell.stock(cytosol, "arf6_gga3_tbc1d3", U)
gef = cell.stock(cytosol, "active_rabex5_rabaptin5", U)
patch = cell.stock(cytosol, "macropinocytic_membrane_pulse", U)
route = IndirectRab5(arf=active, scaffold=scaffold, adaptor=adaptor, docked=docked,
                     gef=gef, patch=patch, rab=rab, early=early, gtp=gtp, gdp=gdp)
supply = synthesis(gef, 0.05 * U / T, source="Assume GAPVD1 assembly scale.")
loss = degradation(gef, 0.1 / T, source="Assume 10 T mean active lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {
    scaffold: 0 * U, adaptor: 1 * U, docked: 0 * U, gef: 0.5 * U, patch: 0 * U,
}

"""Partition shared BRG1 cores into ZEB1-associated CDH1 chromatin.

Reactome R-HSA-9764786, ChIP in 293T and bronchial epithelial 16HBE
cells (PMID 20418909, 35138000). Resolve recruitment only in the
productive epithelial ZEB1 context. Complex subtype is unresolved.
Follow l07_pbaf's exchange approximation. A core leaves the GBAF
reservoir and takes buffered partners at the promoter, returning by
reverse assembly. No claim that intact GBAF is the recruited species.

Assume ZEB1 must lose BRG1 before leaving DNA. Compare recruitment
on and off at fixed ZEB1 export. Each occupied unit extends effective
repression and withholds one motor from global opening. Include it
in the promoter, ZEB1 and SMARCA4 balances. No extra ATP turnover
assigned to binding or assumption of a specific nucleosome move.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l07_pbaf import RemodelerAccess, gbaf
from runs.contributions.l07_zeb1 import bound
from runs.nuclear_inventory import cell, nucleus


class BRG1Recruitment(Component):
    source = (
        "R-HSA-9764786. Assume one available motor per ZEB1 footprint "
        "and recruitment and release on the same scale as ZEB1 binding. "
        "Effective 2 T residence absorbs core exchange."
    )
    footprint: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(
        rate=capture * footprint * motor,
        per_cycle=[spend(1, footprint), spend(1, motor), form(1, recruited)],
        publish_extent=True,
    )
    leave = cycle(
        rate=release * recruited,
        per_cycle=[spend(1, recruited), form(1, footprint), form(1, motor)],
    )


recruited = cell.stock(nucleus, "cdh1_zeb1_smarca4", U)
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=bound).named("cdh1_zeb1_access"),
    BRG1Recruitment(footprint=bound, motor=gbaf, recruited=recruited),
)
start: dict[Stock, Quantity] = {recruited: 0 * U}

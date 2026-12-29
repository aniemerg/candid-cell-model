"""Renal peroxisome scenario. Compare ACOT4 CoA recovery and ACAA1
thiolysis at fixed succinyl-CoA input. Each cleavage yields one PAP
and one phosphopantetheine derivative. Succinyl remains esterified.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l08_acot4 import coa, succinyl, peroxisome
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RenalCoaHydrolase(Component):
    source = (
        "A8MXV4 RHEA:50044. PMC5857999 recombinant murine Nudt19 "
        "and kidney localization, doi:10.1002/jimd.70284 substrate "
        "comparison. Transfer free and succinyl-CoA specificity to "
        "human conditionally, omit weak acetyl-CoA route. Assume equal "
        "1 U apparent affinities and ACOT4 1/T turnover. Buffer Mg, "
        "water and protons. Resolve no fragment export."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    pap: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * enzyme / (1 * U + free + acyl)
    cleave = cycle(rate=_rate * free, per_cycle=[move(1, free, plain), form(1, pap)], publish_extent=True)
    divert = cycle(rate=_rate * acyl, per_cycle=[move(1, acyl, ester), form(1, pap)], publish_extent=True)


active, plain, ester, pap = (cell.stock(peroxisome, name, U) for name in
                             ("active_nudt19", "phosphopantetheine", "succinyl_phosphopantetheine", "pap"))
parts: tuple[Component, ...] = (
    Access(pool=succinyl).named("peroxisomal_succinyl_coa_access"),
    synthesis(active, 0 * U/T, source="Optional imported renal NUDT19 supply."),
    degradation(active, 0.05/T, source="Borrow peroxisomal ACOT4 lifetime of 20 T."),
    RenalCoaHydrolase(enzyme=active, free=coa, acyl=succinyl, plain=plain, ester=ester, pap=pap),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, plain, ester, pap)}

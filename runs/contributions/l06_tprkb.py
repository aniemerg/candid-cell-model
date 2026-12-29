"""Vary TPRKB at fixed PRPK and LAGE3:OSGEP. Compare core formation
and GON7 capture. Each new core or pentamer retains one TPRKB and one
PRPK from this pulse. Pre-existing assembled complexes stay available.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_gon7 import core
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KeopsCore(Component):
    source = (
        "Q9Y3C4, PMID 27903914 and DOI 10.1038/s42003-021-01683-4 "
        "support PRPK:TPRKB binding and a structural model with PRPK "
        "contacting OSGEP. Assume pair-first assembly, one of each "
        "protein per core, 1 T association at unit pools and 4 T mean "
        "pair residence. Hold assembled core stable in the short pulse. "
        "No catalytic role assigned to free PRPK or the pair."
    )
    kinase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=binding * kinase * partner,
                    per_cycle=[move(1, kinase, pair), spend(1, partner)])
    detach = cycle(rate=release * pair,
                   per_cycle=[move(1, pair, kinase), form(1, partner)])
    complete = cycle(rate=docking * pair * scaffold,
                     per_cycle=[move(1, pair, assembled), spend(1, scaffold)], publish_extent=True)


prpk, tprkb, pair, scaffold = (
    cell.stock(cytosol, name, U) for name in
    ("available_tp53rk", "available_tprkb", "tp53rk_tprkb", "lage3_osgep")
)
assembly = KeopsCore(kinase=prpk, partner=tprkb, pair=pair, scaffold=scaffold, assembled=core)
parts: tuple[Component, ...] = (assembly,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prpk, tprkb, pair, scaffold)}

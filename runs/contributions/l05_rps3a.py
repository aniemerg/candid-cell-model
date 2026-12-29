"""P61247 and PMID 34516797, one RPS3A on a human processome.
Track actual translation on stable messages and one incorporated
eS1 per RNA. Assume import before accounting for BMS1-RCL1 GTP
delivery. Order is illustrative. The direct BMS1 cohort already
includes eS1. Move some of its incomplete sets to sets below.

Compare matched RPS3A templates with slow versus fast nuclear arrival.
Hold BMS1 and RCL1 inputs fixed, follow loaded factor use and later
40S availability. Include engaged in the cytosolic ribosome inventory
and waiting in both processome and precursor balances.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l05_bms1 as bms, translation
from runs.contributions.l05_rps6 import EarlyBodyAssembly
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Es1Import(Component):
    source = "Borrow eL31 lumped import timing of 1 T."
    new: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=new, target=arrived, rate=transit * new, publish_total=True)


message, engaged, new = (cell.stock(cytosol, name, U) for name in (
    "rps3a_mrna", "rps3a_ribosomes", "new_rps3a",
))
arrived, sets, waiting = (cell.stock(nucleus, name, U) for name in (
    "nucleolar_rps3a", "ssu_sets_without_rps3a_bms1_rcl1", "ssu_waiting_rps3a",
))
parts: tuple[Component, ...] = (
    translation.Translation(message=message, free=translation.free, engaged=engaged, product=new).named("translate_rps3a"),
    Es1Import(new=new, arrived=arrived),
    Access(pool=new).named("rps3a_access"),
    degradation(new, 0.2 / T, source="Borrow uL15 free lifetime without converting hepatocyte hours."),
    EarlyBodyAssembly(sets=sets, precursor=bms.pre_rrna, waiting=waiting, free=arrived,
                      loaded=bms.waiting).named("rps3a_assembly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, engaged, new, arrived, sets, waiting)}

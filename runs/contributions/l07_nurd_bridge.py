"""Partition a pulse of newly available NuRD deacetylase cores.

Reactome R-HSA-9940462. Low et al., Cell Reports S221112472031439X,
native mammalian quantitative MS and structural analysis, support a
2 MTA, 2 HDAC, 4 RBBP core with one MBD and one GATAD2. PWWP2A
competes for the core. Treat the paralogs as alternatives and allow
all pairings with equal kinetics absent measured selectivity. Count
new core sets separately from intact NuRD and its buffered exchange
route. No ATP-dependent remodeling assigned before CHD recruitment.

Give 0.5 U core, 1 U K36me3 and 0.5 U of each MBD. Compare 0 vs
0.5 U GATAD2A at fixed GATAD2B. More bridge occupancy can reduce
PWWP2A-dependent K9 removal, preserving K9ac. Sum free, PWWP2A-bound
and four bridged forms for core balance, adding cumulative free loss
and subtracting cumulative supply. Each bridge holds one of each partner.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.acetylation import Deacetylation
from runs.contributions import l07_pwwp2a as p, l07_kdm4a as k, l07_saga as s
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import acetylated, cell, nucleus, unmarked


class NuRDBridge(Component):
    source = (
        "R-HSA-9940462, PMC5734987. Lump paired recruitment without "
        "assuming order. Borrow the 1/T encounter at unit amounts and "
        "2 T residence from l07_mbd3. Bound subunits protected from loss."
    )
    available: Stock = reads_amount(U)
    mbd: Stock = reads_amount(U)
    gatad: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(
        rate=association * available * mbd * gatad,
        per_cycle=[spend(1, available), spend(1, mbd), spend(1, gatad), form(1, bound)],
        publish_extent=True,
    )
    return_core = cycle(
        rate=release * bound,
        per_cycle=[spend(1, bound), form(1, available), form(1, mbd), form(1, gatad)],
    )


core = cell.stock(nucleus, "free_mta_hdac_rbbp_core", U)
mbd2 = cell.stock(nucleus, "free_mbd2", U)
mbd3 = cell.stock(nucleus, "free_mbd3", U)
gatad2a = cell.stock(nucleus, "free_gatad2a", U)
gatad2b = cell.stock(nucleus, "free_gatad2b", U)
local = cell.stock(nucleus, "pwwp2a_new_core_recruited", U)
free = (core, mbd2, mbd3, gatad2a, gatad2b)
start: dict[Stock, Quantity] = {stock: 0 * U for stock in (*free, local)}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=p.reader).named("pwwp2a_core_access"),
    p.PwwpCapture(
        reader=p.reader, source_complex=core, signal=k.me3, docks=k.docks, active=local,
    ).named("new_core_capture"),
    p.LocalK9Removal(catalyst=local, substrate=s.k9_ac, recovered=s.k9_free).named("new_core_k9"),
)
for stock in free:
    parts += (
        pt.synthesis(stock, 0 * U / T, source="Optional new core or partner supply."),
        pt.degradation(stock, 0.05 / T, source="Assume 20 T free lifetime as for intact NuRD."),
        RemodelerAccess(pool=stock).named(stock.key.replace(".", "_") + "_access"),
    )

bridges = {
    "mbd2_a": (mbd2, gatad2a), "mbd2_b": (mbd2, gatad2b),
    "mbd3_a": (mbd3, gatad2a), "mbd3_b": (mbd3, gatad2b),
}
bridged = {}
for key, (reader, adaptor) in bridges.items():
    complexed = cell.stock(nucleus, "nurd_core_" + key, U)
    bridged[key] = complexed
    start[complexed] = 0 * U
    parts += (
        NuRDBridge(available=core, mbd=reader, gatad=adaptor, bound=complexed).named("bridge_" + key),
        RemodelerAccess(pool=complexed).named("bridge_access_" + key),
    )

# Assume one intact-NuRD equivalent of K27 activity per deacetylase
# module before and after bridging. The PWWP2A state uses K9 instead.
for catalyst in (core, *bridged.values()):
    parts += (
        Deacetylation(catalyst=catalyst, substrate=acetylated, recovered=unmarked).named(
            "erase_" + catalyst.key.replace(".", "_")
        ),
    )


from runs.protein_lifetimes import lifetime as measured_lifetime

life_gatad2a = measured_lifetime("GATAD2A", gatad2a)
parts = life_gatad2a.renew(parts)
start.update(life_gatad2a.start)

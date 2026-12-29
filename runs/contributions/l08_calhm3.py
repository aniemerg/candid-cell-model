"""CALHM3 Q86XJ0 RHEA:75687. PMID 29681531 supports the rapid
taste-cell heteromer. PMID 30804437 supports basolateral sorting
in polarized cells. Count folded CALHM1 and CALHM3 in complete
pore-load equivalents of each species because their ratio remains
unresolved. Do not infer a dimer or apply homomer stoichiometry.

Compare P2X3 occupancy and cytosolic ATP at fixed CALHM1 while
varying CALHM3. Count each input separately with assembled, loaded,
outbound, Golgi, closed, open and retired pores. Use only the new
ER pulse as input, with the original preassembled supply left off.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l11_calhm1 import closed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Heteromer(Component):
    source = (
        "Assume folded subunit sets meet in the ER with association "
        "1/(U T). Borrow common coat and surface delivery rates "
        "and assume efficient basolateral sorting. Ignore unassembled "
        "loss during a brief pulse. Surface retirement belongs to CALHM1."
    )
    one: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * one * three,
                     per_cycle=[spend(1, one), spend(1, three), form(1, assembled)], publish_extent=True)


one = cell.stock(cytosol, "er_calhm1_sets", U)
three = cell.stock(cytosol, "er_calhm3_sets", U)
er, loaded, outbound, golgi = (
    cell.stock(cytosol, "calhm13_" + stage, U) for stage in ("er", "loaded", "outbound", "golgi")
)
parts: tuple[Component, ...] = (
    Heteromer(one=one, three=three, assembled=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=loaded, outbound=outbound,
                 arrived=golgi).named("calhm13_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("calhm13_delivery"),
)
start: dict[Stock, Quantity] = {p: 0 * U for p in (one, three, er, loaded, outbound, golgi)}

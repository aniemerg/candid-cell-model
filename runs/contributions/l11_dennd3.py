"""Energy-responsive ULK1 can change both autophagosome birth and delivery.

Compare closed carrier residence and lysosomal delivery at fixed ULK1
and supplied DENND3, varying the Rab12-GDP pulse. The original fusion
cycle still spends each SNARE set and lysosomal slot. Count both forms
of each switch, and two phosphates per activated GEF.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l09_ulk import kinase
from runs.contributions.l09_phagophore import closed
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab12Mobilization(Component):
    source = (
        "R-HSA-8876446, PMID 25925668 human cell starvation response, "
        "ULK-dependent S554/S572 modification and active Rab12 association "
        "with LC3 carriers. Treat unmodified exchange as negligible in "
        "this inducible pool. Borrow DENND1A unit phosphorylation and "
        "2 T effective dephosphorylation scales, assuming rapid second "
        "transfer. Match BLOC3 exchange and lumped hydrolysis. Assume "
        "0.25/T basal encounter limit and 0.5/T at half a Rab unit, "
        "matching fusion demand at initial 0.25 U SNARE and 1 U slots."
    )
    ulk: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    modification = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(0.5 / T, nonnegative=True)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=modification * ulk * free * atp,
                 per_cycle=[move(1, free, marked), move(2, atp, adp)])
    restore = cycle(rate=removal * marked, per_cycle=[move(1, marked, free), form(2, pi)])
    load = cycle(rate=exchange * marked * inactive * donor,
                 per_cycle=[move(1, inactive, active), move(1, donor, displaced)], publish_extent=True)
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, inactive), form(1, pi)])


free, marked, inactive, active = (
    cell.stock(cytosol, name, U) for name in
    ("dennd3", "dennd3_ps554_ps572", "rab12_gdp", "rab12_gtp")
)
route = Rab12Mobilization(ulk=kinase, free=free, marked=marked, atp=atp_c, adp=adp_c,
                          pi=phosphate_c, donor=gtp, displaced=gdp,
                          inactive=inactive, active=active, cargo=closed)
supply = synthesis(free, 0 * U / T, source="Optional DENND3 pulse only.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime, protected when modified.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (route, supply, loss,
    SharedDraw(pool=free).named("cytosol_dennd3_shared_draw"))
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, marked, inactive, active)}

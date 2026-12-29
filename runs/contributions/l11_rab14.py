"""Return internal ADAM10 to the protease pool used by CDH1 and NOTCH1.

Redistribute an initial surface cohort between surface and endosome.
The l05_mir449 supply and loss still act at the surface. Include both
forms in the protease balance. Each completed Rab14 cycle exchanges one
GDP for GTP and returns phosphate while retaining GDP on the Rab.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l05_mir449 import adam10
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab14Return(Component):
    source = (
        "P61106 RHEA:19669, PMID 22595670 FAM116A-dependent Rab14 "
        "exchange and ADAM10 recycling in migrating cells. Assume "
        "active endosomal Rab14 licenses return without consumption. "
        "Use BLOC3 illustrative unit exchange and 0.25/T net reset "
        "including endogenous GAPs. Assume 1 T transit at unit active "
        "Rab. Water and protons buffered. Hold total Rab constant "
        "during redistribution. PMID 29449567 hepatocyte hours are "
        "not mapped to this time scale."
    )
    gef: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    exchange = parameter(1 / (U * U * T), nonnegative=True)
    hydrolysis = parameter(0.25 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=exchange * gef * inactive * donor,
                 per_cycle=[move(1, inactive, active), move(1, donor, displaced)])
    reset = cycle(rate=hydrolysis * active, per_cycle=[move(1, active, inactive), form(1, pi)])
    deliver = flow(source=inside, target=surface, rate=transit * active * inside, publish_total=True)


gef, inactive, active, inside = (
    cell.stock(cytosol, name, U) for name in
    ("endosomal_dennd6a", "rab14_gdp", "endosomal_rab14_gtp", "endosomal_adam10")
)
route = Rab14Return(gef=gef, inactive=inactive, active=active, donor=gtp,
                    displaced=gdp, pi=phosphate_c, inside=inside, surface=adam10)
supply = synthesis(gef, 0.05 * U / T, source="Assume balanced 0.5 U GEF as for RalGPS1.")
loss = degradation(gef, 0.1 / T, source="Assume 10 T effective lifetime as for RalGPS1.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {gef: 0.5 * U, inactive: 0 * U, active: 0 * U, inside: 0 * U}

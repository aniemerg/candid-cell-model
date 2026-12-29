"""Q99808 RHEA:75343. Extend the ADA2 module's dilute ENT1 exchange.
Use apparent human ENT1 adenosine Km 40 µM in PK15 cells (PMID
10722669), or 0.040 U at 1 mM/U in equal volumes. Do not pool the
62 µM estimate from PMID 12527552. Retain existing ENT1 turnover
and supply. The hepatocyte protein lifetime cannot calibrate T here.

Compare CD73-derived adenosine with cytosolic kinase present or absent.
Trapping can maintain inward transport and reduce ADA2 deamination.
Bath plus cytosolic adenosine gains CD73 extent and loses ADA2 and ADK
extents. Each ADK turnover transfers one ATP phosphate to form AMP.
"""

from cellmodel import (
    Component, Flow, Quantity, Stock, T, U, control, cycle, flow, move, parameter, reads_amount, reads_flow,
)
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_ada2 import adenosine, carrier, inside, outside, route
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ent1Competition(Component):
    source = (
        "Assume symmetric competition, common transit coefficient "
        "matching dilute ENT1, and a fourfold weaker inosine affinity "
        "as an illustrative approximation. Scale both pre-existing "
        "inosine flows by the same free fraction."
    )
    sites: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    ino_o: Stock = reads_amount(U)
    ino_i: Stock = reads_amount(U)
    uptake: Flow = reads_flow(U / T)
    release: Flow = reads_flow(U / T)
    km = parameter(0.04 * U, within=(0.001, 1000))
    coefficient = parameter(1 / (U * T), nonnegative=True)
    _load = 1 + (bath + cyt) / km + (ino_o + ino_i) / (4 * km)
    compete_in = control(target=uptake, replace=uptake.baseline / _load)
    compete_out = control(target=release, replace=release.baseline / _load)
    enter = flow(source=bath, target=cyt, rate=coefficient * sites * bath / _load, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=coefficient * sites * cyt / _load, publish_total=True)


class AdenosineSalvage(Component):
    source = (
        "Human ADK P55263 PMID 8577746. Assume mature short cytosolic "
        "isoform with permissive magnesium, dilute substrate and ATP "
        "dependence. Match dilute ENT1 hazard at unit ATP and kinase. "
        "Omit substrate inhibition."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    trap = cycle(rate=activity * active * substrate * donor,
                 per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


cyt = cell.stock(cytosol, "adenosine", U)
active = cell.stock(cytosol, "cytosolic_adk_short", U)
transport = Ent1Competition(sites=carrier, bath=adenosine, cyt=cyt, ino_o=outside, ino_i=inside,
                            uptake=route.enter, release=route.exit_cell)
salvage = AdenosineSalvage(active=active, substrate=cyt, product=amp, donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    transport, salvage,
    Access(pool=adenosine).named("external_adenosine_access"),
    Access(pool=cyt).named("cytosolic_adenosine_access"),
    synthesis(active, 0 * U / T, source="Optional active kinase pulse."),
    degradation(active, 0.05 / T, source="Borrow PNP mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {cyt: 0 * U, active: 0 * U}

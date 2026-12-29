"""An EGF-responsive p90 RSK pulse partitions 40S and eIF4B demand.

OPM-P01133-P62753 names an upstream stimulus. Start at a supplied
cytosolic active RSK pulse downstream of ERK. PMID 17360704 supports
RPS6 Ser235/236 phosphorylation by RSK and increased cap association.
Select Ser235 as one tracked site in the existing single-phosphate
RPS6 cohort. Assume eIF4B Ser422 uses the same available RSK population
(PMID 16763566). PMID 30126195 supports nuclear trafficking after EGF.
Use one way transit for the pulse, supplying the METTL1 regulator.

At equal active kinase input vary free 40S and compare eIF4B reserve
release, nuclear RSK arrival and small subunit reservation. Bound RSK
holds one 40S. One ATP per marked allotment, no direct EGF reaction.
Do not infer a cell-wide translation multiplier from cap association.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_mettl1_s27 import rsk as nuclear
from runs.contributions.l05_processome import mature
from runs.contributions.l06_linear import accessory
from runs.contributions.l06_s6k2 import reserve
from runs.contributions.l06_s6k2_rps6 import marked
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RskAllocation(Component):
    source = (
        "Borrow S6K2 encounter and transfer scales, 1/T at unit inputs. "
        "Assume 2 T mean nuclear transit and 2/T free factor allocation "
        "across 40S capture, transit and turnover."
    )
    kinase: Stock = reads_amount(U)
    small: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(kinase, capacity=ceiling * kinase, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    modification = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * kinase * small, per_cycle=[spend(1, kinase), move(1, small, bound)])
    s6 = cycle(rate=modification * bound * atp,
               per_cycle=[move(1, bound, marked), form(1, kinase), move(1, atp, adp)], publish_extent=True)
    eif4b = cycle(rate=recruitment * kinase * reserve * atp,
                  per_cycle=[move(1, reserve, available), move(1, atp, adp)], publish_extent=True)
    enter = flow(source=kinase, target=nuclear, rate=transit * kinase, publish_total=True)


active = cell.stock(cytosol, "active_p90_rsk", U)
bound = cell.stock(cytosol, "p90_rsk_bound_40s", U)
route = RskAllocation(kinase=active, small=mature, bound=bound, marked=marked,
                      reserve=reserve, available=accessory, nuclear=nuclear, atp=atp_c, adp=adp_c)
supply = synthesis(active, 0 * U / T, source="Optional net cytosolic activation after upstream ERK signaling.")
loss = degradation(active, 0.1 / T, source="Borrow nuclear RSK free lifetime of 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}

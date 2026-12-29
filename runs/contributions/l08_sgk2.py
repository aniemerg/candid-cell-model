"""Q9HBY8 RHEA:17989. PMID 20926631, opossum kidney cells:
active SGK2 increased surface NHE3 and Na/H exchange. Extrapolate
to an optional human proximal tubule pulse. Enhanced delivery rather
than slower endocytosis is an assumption. Count an effective serine
phosphate on the trafficking complex without assigning the unknown
direct substrate or a site on human NHE3.

Compare MAST2 substrate and Na/K pump flux at equal intracellular
reserve. Total exchanger includes reserve, committed, and both apical
states. Count one phosphate in each committed complex until delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_mast2 import carrier
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nhe3Recruitment(Component):
    source = (
        "Borrow MAST2 unit-input kinase scale. Assume one exchanger per "
        "trafficking unit, 1 T transit and rapid mark removal at insertion. "
        "Buffer Mg, water and protons. No retrieval in this short pulse."
    )
    kinase: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    committed: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * reserve * atp,
                 per_cycle=[move(1, reserve, committed), move(1, atp, adp)], publish_extent=True)
    deliver = cycle(rate=transit * committed,
                    per_cycle=[move(1, committed, surface), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_sgk2", U)
reserve = cell.stock(cytosol, "nhe3_internal_reserve", U)
committed = cell.stock(cytosol, "sgk2_marked_nhe3_carrier_complex", U)
route = Nhe3Recruitment(kinase=active, reserve=reserve, committed=committed,
                        surface=carrier, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=reserve).named("nhe3_reserve_access"),
    synthesis(active, 0 * U / T, source="Optional kinase cohort."),
    degradation(active, 0.05 / T, source="Assume 20 T lifetime as for MAST2."),
)
start: dict[Stock, Quantity] = {active: 0 * U, reserve: 0 * U, committed: 0 * U}

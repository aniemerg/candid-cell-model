"""Vary ERLN with a SERCA3 pulse and compare ER calcium recovery
and ATP use alongside SERCA2b. Count one free or bound pump and
one ERLN per occupied unit, one modeled calcium per ATP as in ATP2A3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_atp2a3 import LowerAffinityRecovery, active, calcium, stored, atp_c, adp_c, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ElnContact(SkaPairing):
    source = (
        "P0DI80 PMC5696797 endoregulin association and calcium uptake "
        "with mouse SERCA3a in COS-7 homogenates. Apply to a human "
        "SERCA3a pulse. Borrow ARLN one-monomer occupancy, 1/(U T) "
        "association and 1/T escape."
    )


class ElnPump(LowerAffinityRecovery):
    source = (
        "PMC5696797 lower apparent calcium affinity. Borrow an assumed "
        "1.5-fold midpoint increase as for ARLN on SERCA2b. Preserve "
        "ATP2A3 turnover, effective calcium coupling and buffered water "
        "and protons. No basal activity change in unoccupied pumps."
    )


free = cell.stock(cytosol, "er_erln_monomer", U)
held = cell.stock(cytosol, "erln_serca3", U)
parts: tuple[Component, ...] = (
    ElnContact(first=free, second=active, pair=held, off=1 / T),
    ElnPump(pump=held, free=calcium, lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c, half=1.5 * U),
    Access(pool=active).named("free_serca3_access"),
    Access(pool=free).named("free_erln_access"),
    synthesis(free, 0 * U / T, source="Optional ER endoregulin pulse."),
    degradation(free, 0.02 / T, source="Borrow ARLN free lifetime of 50 T."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

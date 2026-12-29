"""R-HSA-9730412. PMID 18039926 supports ET-1 stimulation of
MITF-M expression through CREB in cultured human melanocytes.
Resolve EDNRB occupancy using the same ET-1 boundary as EDNRA.
Represent the cAMP-linked contribution by an occupancy-dependent
fraction of existing nuclear PKA beta directed to CREB1. Assume
rapid coupling and omit second messenger generation in this branch.
The separate nuclear RSK pathway remains available.

At matched ECE2 output and PKA supply vary EDNRB. Follow CREBBP
capture and MITF transcript supply. Count ET-1 and receptor in
occupied sites. Each S133 transfer consumes one ATP and releases ADP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l01_ednra as et, l06_creb1 as creb
from runs.contributions.l04_gpkow import nuclear
from runs.contributions.l05_mitf import PmelBinding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EtBinding(PmelBinding):
    source = "Use EDNRA association and escape scales. Count one ligand per receptor."


class EtCrebResponse(Component):
    source = "Assume 0.5 U occupied half response and RSK-scale transfer for the added PKA input."
    occupied: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * free * kinase * atp * occupied / (0.5 * U + occupied),
                     per_cycle=[move(1, free, marked), move(1, atp, adp)], publish_extent=True)


receptor = cell.stock(cytosol, "surface_ednrb", U)
occupied = cell.stock(cytosol, "et1_ednrb", U)
parts: tuple[Component, ...] = (
    EtBinding(factor=et.outside, vacant=receptor, bound=occupied, off=1 / T),
    EtCrebResponse(occupied=occupied, kinase=nuclear, free=creb.free, marked=creb.marked,
                   atp=creb.atp_c, adp=creb.adp_c),
    Access(pool=et.outside).named("et1_access"),
    Access(pool=creb.free).named("free_creb1_access"),
    Access(pool=receptor).named("ednrb_access"),
    synthesis(receptor, 0 * U / T, source="Optional EDNRB surface delivery."),
    degradation(receptor, 0.05 / T, source="Assume free lifetime long relative to ET-1 residence."),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, occupied: 0 * U}

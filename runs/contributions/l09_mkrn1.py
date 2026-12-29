"""Q9UHC7. PMID 19536131 supports basal ubiquitin-dependent p21
turnover by MKRN1 in human cell studies. Select unbound nuclear
p21 as the eligible fraction. Use the same parent-equivalent peptide
counter as PSME3 but return an uncapped slot to the nuclear pool.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_psme3 import client, products
from runs.contributions.l09_spop import nuclear_donor, nuclear_slots, Tagging
from runs.contributions.l09_turnover import Access, Process
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


active = cell.stock(nucleus, "active_mkrn1", U)
tagged = cell.stock(nucleus, "mkrn1_tagged_p21", U)
occupied = cell.stock(nucleus, "proteasome_tagged_p21", U)
# Match the nuclear SPOP 1/(U² T) encounter per donor package. Vary
# MKRN1 at fixed PSME3 rings. Only the first route incurs donor cost.
# Add tagged and occupied to the p21 balance and occupied to slot usage.
parts: tuple[Component, ...] = (
    Tagging(ligase=active, donor=nuclear_donor, client=client, tagged=tagged).named("mkrn1_p21"),
    Access(pool=client).named("nuclear_p21_access"),
    Delivery(extracted=tagged, available=nuclear_slots, occupied=occupied).named("deliver_ub_p21"),
    Process(bound=occupied, free=nuclear_slots, products=products).named("process_ub_p21"),
    synthesis(active, 0.025 * U / T, source="Assume effective arrival matching PSME3 rings."),
    degradation(active, 0.1 / T, source="Borrow 10 T PSME3 idle lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.25 * U, tagged: 0 * U, occupied: 0 * U}

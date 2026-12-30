"""At fixed peripheral Rab8A and basal Rabin8 compare PKD2 entry
and endosomal pump demand across SNX10 pulses. Count one assembled
pump and one SNX10 in the centrosomal site. Rab8A stays GDP-loaded
during delivery, prior to exchange by Rabin8.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_ahi1 import remote, resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_rave import assembled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CentrosomalPump(Component):
    source = (
        "Q9Y5X0 PMID 21844891 SNX10-V-ATPase interaction, centrosomal "
        "targeting and Rab8a trafficking in ciliogenesis. Assume "
        "reversible 1:1 tethering of an assembled pump away from the "
        "endosomal pool. Borrow 1 T capture and 2 T residence from "
        "mRAVE-scale dynamics. Use occupancy as a trafficking cue "
        "without assigning local ATP hydrolysis or proton transport. "
        "Assume a route parallel to AHI1 at its unit capture rate."
    )
    nexin: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    peripheral: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * nexin * pump, per_cycle=[move(1, pump, site), spend(1, nexin)])
    leave = cycle(rate=release * site, per_cycle=[move(1, site, pump), form(1, nexin)])
    deliver = flow(source=peripheral, target=basal, rate=transit * site * peripheral, publish_total=True)


free = cell.stock(cytosol, "available_snx10", U)
site = cell.stock(cytosol, "centrosomal_snx10_v_atpase", U)
parts: tuple[Component, ...] = (
    CentrosomalPump(nexin=free, pump=assembled, site=site, peripheral=remote, basal=resting),
    Access(pool=assembled).named("assembled_pump_access"),
    Access(pool=remote).named("peripheral_rab8a_access"),
    Access(pool=free).named("snx10_access"),
    synthesis(free, 0 * U / T, source="Optional SNX10 pulse."),
    degradation(free, 0.1 / T, source="Borrow Rabin8 10 T residence for free nexin."),
)
start: dict[Stock, Quantity] = {free: 0 * U, site: 0 * U}


# SNX10 (UniProt Q9Y5X0, GO:0051117) supplies the cytosol pool read by CentrosomalPump.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "SNX10", free, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

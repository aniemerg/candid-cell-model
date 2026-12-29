"""Compare PC flipping on the two established surface patches at
fixed unpaired ATP8B1/2 and variable CDC50B supply. Follow COPII
availability. Count one CDC50B per newly paired pump through loss.
Keep the independent preassembled backgrounds fixed or omit them
for this comparison, including initial ATP8B1 and direct supplies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l04_atp8b1 import active
from runs.contributions.l05_atp8b2 import er
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CdcPairing(Component):
    source = (
        "Q3MIR4 PMC3000991 human CDC50-dependent ATP8B surface "
        "localization and CPX-6303 for ATP8B2-CDC50B. Assume one "
        "CDC50B per ER partner, stable through trafficking, equal "
        "effective 1/(U T) encounters, no unpaired export for this "
        "added cohort. Use ATP8B2 COPII sorting and generic 2 T "
        "Golgi dispatch for ATP8B1. Existing PC flip and loss laws "
        "apply irrespective of accessory subunit at the surface."
    )
    accessory: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * pump * accessory,
                     per_cycle=[move(1, pump, paired), spend(1, accessory)], publish_extent=True)


beta, one, two, paired, loaded, outbound, golgi = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_free_cdc50b", "er_free_atp8b1", "er_free_atp8b2", "er_atp8b1_cdc50b",
        "copii_atp8b1_cdc50b", "outbound_atp8b1_cdc50b", "golgi_atp8b1_cdc50b",
    )
)
parts: tuple[Component, ...] = (
    CdcPairing(accessory=beta, pump=one, paired=paired).named("cdc50b_atp8b1"),
    CdcPairing(accessory=beta, pump=two, paired=er).named("cdc50b_atp8b2"),
    Budding(cargo=paired, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("atp8b1_export"),
    SurfaceDelivery(arrived=golgi, exposed=active).named("atp8b1_delivery"),
    *(part for protein, name in ((beta, "cdc50b"), (one, "atp8b1"), (two, "atp8b2")) for part in (
        Access(pool=protein).named(name + "_er_assembly_access"),
        synthesis(protein, 0 * U / T, source="Optional individual ER chain supply."),
        degradation(protein, 0.2 / T, source="Assume orphan lifetime half the surface pump lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

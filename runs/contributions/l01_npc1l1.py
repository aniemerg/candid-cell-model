"""One optional intestinal NPC1L1 pulse supplies shared internal sterol.

Track luminal cholesterol, internalized cargo and the pre-existing
accessible sterol pool including its downstream sinks (e.g. SOAT1).
Carrier amount is conserved across recycling, surface and loaded states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l02_sc5d import cholesterol
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SterolUptake(Component):
    source = (
        "Q9UHC9 742335 IMP. PMID 16407187 reports cholesterol-dependent "
        "surface redistribution in a hepatoma line expressing human NPC1L1. "
        "Borrow feedback direction for an apical surface. Pool uptake and "
        "endocytosis. One loaded carrier represents one cholesterol equivalent, "
        "with implicit micellar delivery and endosomal sorting. Assume "
        "accessible internal cholesterol proxies feedback on recycling."
    )
    resting: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    # Match the 0.5/T ORP2 reference hazard at 1 U internal sterol.
    # Assume unit-input uptake and unloading each take 1 T.
    recycle = parameter(1 / T, nonnegative=True)
    feedback = parameter(1 / U, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    expose = flow(source=resting, target=surface, rate=recycle * resting / (1 + feedback * internal))
    import_sterol = cycle(
        rate=capture * surface * lumen,
        per_cycle=[spend(1, surface), spend(1, lumen), form(1, loaded)],
    )
    unload = cycle(
        rate=delivery * loaded,
        per_cycle=[spend(1, loaded), form(1, resting), form(1, internal)], publish_extent=True,
    )


resting = cell.stock(cytosol, "npc1l1_recycling", U)
surface = cell.stock(cytosol, "apical_npc1l1", U)
loaded = cell.stock(cytosol, "internalized_npc1l1_cholesterol", U)
lumen = cell.stock(cytosol, "intestinal_luminal_cholesterol", U)
route = SterolUptake(resting=resting, surface=surface, loaded=loaded, lumen=lumen, internal=cholesterol)
# l01_lima1_myo5b carries the same recycling carriers to the surface.
parts: tuple[Component, ...] = (route, Access(pool=resting).named("npc1l1_recycling_access"))
# Supply resting and lumen to start the pulse. Omit carrier renewal.
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, surface, loaded, lumen)}

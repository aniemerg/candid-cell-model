"""At fixed PCSK9 and native LDL compare particle entry and
lysosomal commitment with or without surface TMEM97 and PGRMC1.
Follow recycled LDLR after its glycan-resolved first pass. Count
one receptor and both accessory proteins per ternary and loaded unit.
Only loaded carries a particle. Internal receptor returns via Commander.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_galnt11 import ldl, delivered
from runs.contributions.l08_ldlr import surface, internal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RapidLdl(Component):
    source = (
        "Q5BJF2 PMID 30443021 cellular evidence for rapid LDL uptake "
        "through TMEM97-PGRMC1-LDLR. Select the surface cohort and "
        "assume one partner each, with no competing PCSK9 encounter "
        "while occupied. Choose assembly before LDL binding. Borrow "
        "LDLR unit encounter and 2 T residence and assume twice the "
        "1/T basal uptake hazard on the loaded complex. Lump scission, "
        "acid release and immediate partner return. Treat basal LDLR "
        "entry as particle-free. No oxysterol regulation inferred."
    )
    sensor: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    returning: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    entry = parameter(2 / T, nonnegative=True)
    recruit = cycle(rate=assemble * sensor * partner * receptor,
                    per_cycle=[move(1, receptor, ternary), spend(1, sensor), spend(1, partner)])
    leave = cycle(rate=off * ternary,
                  per_cycle=[move(1, ternary, receptor), form(1, sensor), form(1, partner)])
    bind = cycle(rate=binding * ternary * ligand,
                 per_cycle=[move(1, ternary, loaded), spend(1, ligand)])
    detach = cycle(rate=off * loaded, per_cycle=[move(1, loaded, ternary), form(1, ligand)])
    deliver = cycle(rate=entry * loaded,
                    per_cycle=[move(1, loaded, returning), form(1, cargo), form(1, sensor), form(1, partner)],
                    publish_extent=True)


sensor, partner, ternary, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_tmem97", "surface_pgrmc1", "tmem97_pgrmc1_ldlr", "tmem97_pgrmc1_ldlr_ldl",
    )
)
parts: tuple[Component, ...] = (
    RapidLdl(sensor=sensor, partner=partner, receptor=surface, ternary=ternary, ligand=ldl,
             loaded=loaded, returning=internal, cargo=delivered),
    Access(pool=ternary).named("tmem97_ldlr_access"),
    Access(pool=loaded).named("tmem97_ldl_access"),
    *(part for protein, name in ((sensor, "tmem97"), (partner, "pgrmc1")) for part in (
        Access(pool=protein).named(name + "_surface_access"),
        synthesis(protein, 0 * U / T, source="Optional surface cohort."),
        degradation(protein, 0.05 / T, source="Assume 20 T free surface lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_pgrmc1 = measured_lifetime("PGRMC1", partner)
parts = life_pgrmc1.renew(parts)
start.update(life_pgrmc1.start)

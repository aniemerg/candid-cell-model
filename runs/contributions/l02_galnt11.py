"""Follow an LDLR linker glycan through first LDL capture and recycling.

Q8NCW6 RHEA:23956. PMC5949982 Table 1 reports about fivefold lower
LDL affinity for receptor constructs expressed without GalNAc-T11
in CHO cells. Cellular measurements support a requirement for sialic
acid. Borrow only the affinity ratio, assuming equal association and
one representative linker per receptor. Choose a simple sialylated
core 1 route with existing enzymes. Exact downstream isoforms and
site occupancy are uncertain.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l01_galnt1 import c1galt1, donor
from runs.contributions.l03_dystroglycan import cmp, golgi_stock, udp
from runs.contributions.l06_st6galnac2 import donor as sialic
from runs.contributions.l08_ldlr import internal
from runs.contributions.l10_st3gal1 import st3gal1
from runs.contributions.l12_lactose import GalTransfer, gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def passage(name: str, precursor: Stock, exposed: Stock, bound: Stock, weight: float) -> Component:
    class FirstPass(Component):
        source = (
            "Allow Golgi exit from each stage at 0.5/T as in SurfaceDelivery. "
            "Resolve affinity on the first ligand-dependent internalization "
            "only. Receptor then merges into Commander-dependent recycling. "
            "Assume ligand separation in the endosome and one particle per "
            "bound receptor. No PCSK9 encounters before first uptake."
        )
        precursor: Stock = reads_amount(U)
        exposed: Stock = reads_amount(U)
        ligand: Stock = reads_amount(U)
        bound: Stock = reads_amount(U)
        receptor: Stock = reads_amount(U)
        particle: Stock = reads_amount(U)
        export = parameter(0.5 / T, nonnegative=True)
        association = parameter(1 / (U * T), nonnegative=True)
        release = parameter(0.5 * weight / T, nonnegative=True)
        uptake = parameter(1 / T, nonnegative=True)
        limit = parameter(4 / T, nonnegative=True)
        access = share(precursor, capacity=limit * precursor, grant=proportional)
        bound_access = share(bound, capacity=limit * bound, grant=proportional)
        deliver = flow(source=precursor, target=exposed, rate=export * precursor)
        bind = cycle(rate=association * exposed * ligand,
                     per_cycle=[move(1, exposed, bound), spend(1, ligand)])
        unbind = cycle(rate=release * bound,
                       per_cycle=[move(1, bound, exposed), form(1, ligand)])
        enter = cycle(rate=uptake * bound,
                      per_cycle=[move(1, bound, receptor), form(1, particle)], publish_extent=True)


    return FirstPass(precursor=precursor, exposed=exposed, ligand=ldl, bound=bound,
                     receptor=internal, particle=delivered).named(name)


class LDLAccess(Component):
    source = "Allow four simultaneous unit LDL demands before proportional sharing."
    ligand: Stock = reads_amount(U)
    limit = parameter(4 / T, nonnegative=True)
    access = share(ligand, capacity=limit * ligand, grant=proportional)


active = golgi_stock("active_galnt11")
bare, initiated, core, capped = stages = tuple(
    golgi_stock("ldlr_" + name) for name in ("bare", "galnac", "core1", "sialylated")
)
ldl = cell.stock(cytosol, "outside_native_ldl", U)
delivered = cell.stock(cytosol, "endosomal_native_ldl", U)
parts: tuple[Component, ...] = (
    LDLAccess(ligand=ldl),
    # Delivery to the lysosome in l09_ldl_to_lysosome draws on the endosomal
    # particles beside the routes that already read them, so the pool has
    # one shared policy here, with its declaration.
    LDLAccess(ligand=delivered).named("endosomal_native_ldl_access"),
    synthesis(active, 0.05 * U / T, source="Assume steady Golgi delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow GALNT1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, ldl: 0 * U, delivered: 0 * U}
# Use GalTransfer for single donor accounting and 1/T unit hazard only.
for catalyst, sugar, before, after, released, label in (
    (active, donor, bare, initiated, udp, "galnt11"),
    (c1galt1, gal, initiated, core, udp, "c1galt1"),
    (st3gal1, sialic, core, capped, cmp, "st3gal1"),
):
    parts += (GalTransfer(active=catalyst, donor=sugar, acceptor=before, product=after,
                          released=released).named("ldlr_" + label),)

# Keep stages distinct through uptake. Borrow l08_ldlr 2 T residence
# for capped receptor and fivefold faster dissociation for all others.
for stage, name, weight in zip(stages, ("bare", "galnac", "core1", "sialylated"), (5, 5, 5, 1)):
    exposed = cell.stock(cytosol, "first_surface_ldlr_" + name, U)
    bound = cell.stock(cytosol, "ldl_ldlr_" + name, U)
    parts += (passage("ldlr_" + name, stage, exposed, bound, weight),)
    start.update({stage: 0 * U, exposed: 0 * U, bound: 0 * U})
# Vary GALNT11 at fixed bare receptor, native LDL and three donor inputs.
# Count particles outside, bound across four forms and delivered. Uptake
# supplies one receptor to the existing recycling pool per particle.

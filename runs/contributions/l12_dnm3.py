"""Q9UQ16, PMID 17880892. Dynamin-3 couples a spine endocytic
zone to Homer and supports local AMPA receptor recycling. Transfer
neuronal findings to the KIF5C-delivered GluA2 pool. Resolve DNM3
as positioning scaffold, separate from the shared GTP-loaded scission
machinery. Do not assign a GTP hydrolysis to Homer binding.

At equal surface pulse and finite dynamin compare cumulative local
recycling and lateral escape into the bulk surface pool. Count local,
internal and bulk receptors once each. Each anchor holds one effective
Homer site and DNM3 unit. Count one GDP and Pi per scission.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_cdh1_tag import CadherinEntry
from runs.contributions.l09_serpinb13 import idle, loaded
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_kif5c import local
from runs.contributions.l12_rab39b import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZonePositioning(Component):
    source = __doc__
    scaffold: Stock = reads_amount(U)
    homer: Stock = reads_amount(U)
    anchored: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    # Assume attachment and recycling over 1 T at unit input, with
    # twice that residence and slower lateral escape over 4 T.
    limit = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=limit * scaffold, grant=proportional)
    exits = share(local, capacity=limit * local, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recycling = parameter(1 / T, nonnegative=True)
    diffusion = parameter(0.25 / T, nonnegative=True)
    attach = cycle(rate=bind * scaffold * homer, per_cycle=[move(1, scaffold, anchored), spend(1, homer)])
    detach = cycle(rate=off * anchored, per_cycle=[move(1, anchored, scaffold), form(1, homer)])
    escape = flow(source=local, target=bulk, rate=diffusion * local, publish_total=True)
    recycle = flow(source=internal, target=local, rate=recycling * internal, publish_total=True)


class SynapticEntry(CadherinEntry):
    source = "Borrow one GTP per cargo and unit 1/T scission rate. Adaptor denotes positioned zone."


free, homer, zone, internal = (
    cell.stock(cytosol, name, U) for name in (
        "free_dnm3", "available_spine_homer", "homer_dnm3_zone", "spine_endosomal_glua2",
    )
)
parts: tuple[Component, ...] = (
    ZonePositioning(scaffold=free, homer=homer, anchored=zone, local=local, bulk=surface, internal=internal),
    SynapticEntry(surface=local, adaptor=zone, motor=loaded, recycled=idle,
                  released=gdp, phosphate=phosphate_c, delivered=internal),
    synthesis(free, 0 * U / T, source="Optional neuronal pulse."),
    degradation(free, 0.05 / T, source="Assume free DNM3 lasts ten zone residences."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, homer, zone, internal)}

"""PMID 16923393 epithelial junction recruitment, PMID 20868367
ZO-2 PDZ1 association and nuclear localization of YAP2. Restrict
l01_pdlim7.yap to the two-WW-domain isoform. Represent junction
sites as individual accessible claudin tails. Compare TJP1:DNMBP
assembly and PDLIM7 capture across ZO-2 pulses. TJP1 alone is no
longer a proxy for total claudin scaffolding in this comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_pdlim7 import yap
from runs.contributions.l02_tjp1 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class ZoPartition(Component):
    source = (
        "Assume exclusive PDZ1 contacts, one tail per scaffold and "
        "co-entry of mobile ZO-2:YAP. Borrow TJP1 1 T unit encounter "
        "and 2 T residence, 2/T shared access and 1 T nuclear transit. "
        "Stop at intact nuclear complex without assigning Src marks."
    )
    mobile: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    junction: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    site_access = share(tail, capacity=limit * tail, grant=proportional)
    scaffold_access = share(mobile, capacity=limit * mobile, grant=proportional)
    cargo_access = share(cargo, capacity=limit * cargo, grant=proportional)
    loaded_access = share(loaded, capacity=limit * loaded, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * mobile * tail, per_cycle=[move(1, mobile, junction), spend(1, tail)])
    leave = cycle(rate=off * junction, per_cycle=[move(1, junction, mobile), form(1, tail)])
    load = cycle(rate=binding * mobile * cargo, per_cycle=[move(1, mobile, loaded), spend(1, cargo)])
    release = cycle(rate=off * loaded, per_cycle=[move(1, loaded, mobile), form(1, cargo)])
    enter = flow(source=loaded, target=nuclear, rate=transit * loaded, publish_total=True)


mobile = cell.stock(cytosol, "mobile_tjp2", U)
junction = cell.stock(cytosol, "junction_tjp2", U)
loaded = cell.stock(cytosol, "tjp2_yap2", U)
inside = cell.stock(nucleus, "imported_tjp2_yap2", U)
parts: tuple[Component, ...] = (
    ZoPartition(mobile=mobile, tail=sites, junction=junction, cargo=yap, loaded=loaded, nuclear=inside),
)
# All four states retain TJP2. Both complexes with YAP retain one cargo.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, junction, loaded, inside)}

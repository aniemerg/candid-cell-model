"""PMID 26297806 Fig 5, MNR-dependent WDR62 localization precedes
CEP63 accumulation. Supply WDR62 before redistribution instead of
preloading l01_wdr62.free. Compare CEP63 recruitment and OFD1 traffic
at matched MNR supply. Include one WDR62 and one KIAA0753 in transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ofip import ofip
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l01_wdr62 import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MoonrakerLoading(SkaPairing):
    source = (
        "Assume one effective satellite opportunity per mobile MNR "
        "competing with FOR20 assembly. Borrow OFIP unit encounter "
        "1/(U T) and assume 2 T residence. No direct binding required."
    )


class SatelliteArrival(Component):
    source = (
        "Move from dispersed satellites to the pericentrosomal mobile "
        "pool for existing CEP152 capture. Assume permissive tracks, "
        "1 T effective transit and rapid MNR return. Motor unresolved."
    )
    held: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = cycle(rate=transit * held, per_cycle=[move(1, held, available), form(1, adaptor)],
                    publish_extent=True)


remote = cell.stock(cytosol, "wdr62_before_redistribution", U)
held = cell.stock(cytosol, "satellite_mnr_wdr62", U)
parts: tuple[Component, ...] = (
    Access(pool=ofip).named("mnr_partition_access"),
    Access(pool=held).named("mnr_wdr62_access"),
    MoonrakerLoading(first=remote, second=ofip, pair=held),
    SatelliteArrival(held=held, adaptor=ofip, available=free),
)
start: dict[Stock, Quantity] = {remote: 0 * U, held: 0 * U}

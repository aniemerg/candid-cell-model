"""A reversible cytoskeletal pool can delay CUL3 engagement.

R03 O95198 row 84472 IDA (PMID 10397770) supports actin association.
PMID 23838290 supports WNK ubiquitylation. Borrow the direction of WNK3
loss from mouse smooth muscle (https://www.jstage.jst.go.jp/article/jmds/65/1/65_650105/_article/-char/en). Mutual exclusion
between actin association and ligase assembly is a scenario assumption,
not established by combining experiments from different cell types.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l09_spop import Assembly, Tagging, core_c
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class Localization(Component):
    source = (
        "O95198. Assume sparse occupancy with filament amount as a proxy "
        "for recruitment sites. Count adaptor dimers, without consuming "
        "actin. Assume 1 T residence including release on filament loss."
    )
    sites: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    dissociation = parameter(1 / T, nonnegative=True)
    recruit = flow(source=available, target=localized, rate=association * sites * available)
    release = flow(source=localized, target=available, rate=dissociation * localized)


adaptor = cell.stock(cytosol, "klhl2_dimers", U)
localized = cell.stock(cytosol, "actin_associated_klhl2", U)
active = cell.stock(cytosol, "active_crl3_klhl2", U)
client = cell.stock(cytosol, "eligible_wnk3", U)
tagged = cell.stock(cytosol, "tagged_wnk3", U)
busy = cell.stock(cytosol, "proteasome_wnk3", U)
products = cell.stock(cytosol, "wnk3_peptide_equivalents", U)
location = Localization(sites=filament, available=adaptor, localized=localized)
assembly = Assembly(core=core_c, adaptor=adaptor, active=active).named("assemble_klhl2")
tagging = Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_wnk3")
parts: tuple[Component, ...] = (
    location, assembly, tagging, Access(pool=adaptor).named("klhl2_access"),
    synthesis(adaptor, 0.05 * U / T, source="Assume half the KLHL5 input."),
    degradation(active, 0.1 / T, source="Borrow KLHL5 10 T active lifetime."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_wnk3"),
    Process(bound=busy, free=free, products=products).named("process_wnk3"),
)
# Compare with association off at equal filament input. Free, localized
# and assembled adaptor change in sum only through supply and retirement.
start: dict[Stock, Quantity] = {
    adaptor: 0.5 * U, localized: 0 * U, active: 0 * U, client: 0.25 * U,
    tagged: 0 * U, busy: 0 * U, products: 0 * U,
}

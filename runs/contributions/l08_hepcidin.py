"""Q9NP59. Retain l05_cp as sole exporter and source of surface
ferroportin. PMID 23536837 reports co-internalization and lysosomal
loss of hepcidin and ferroportin in labeled cell assays. Assume
binding immediately prevents export, with rapid sorting to a joint
clearance pool. No extra transport or free-carrier turnover.

Compare ferrous delivery to ceruloplasmin during matched ferritin
release. Each committed complex removes one carrier and one ligand.
Include joint degradation extent in both protein balances. No iron
is consumed by this regulatory branch.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_cp import carrier
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CarrierWithdrawal(Component):
    source = (
        "Approximate irreversible capture of eligible outward-facing "
        "carriers during an external hepcidin pulse. Assume buffered "
        "sorting machinery, one T capture at unit hormone and one T "
        "internalization. No calibration to hours."
    )
    hormone: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=association * hormone * surface,
                 per_cycle=[spend(1, hormone), spend(1, surface), form(1, occupied)],
                 publish_extent=True)
    uptake = flow(source=occupied, target=internal, rate=transit * occupied, publish_total=True)


hormone = cell.stock(cytosol, "external_hepcidin", U)
occupied = cell.stock(cytosol, "hepcidin_surface_ferroportin", U)
internal = cell.stock(cytosol, "hepcidin_ferroportin_lysosomal", U)
route = CarrierWithdrawal(hormone=hormone, surface=carrier, occupied=occupied, internal=internal)
loss = degradation(internal, 0.5 / T, source="Assume joint clearance in two transit times.")
parts: tuple[Component, ...] = (route, loss, Access(pool=carrier).named("ferroportin_access"))
start: dict[Stock, Quantity] = {hormone: 0 * U, occupied: 0 * U, internal: 0 * U}

"""PMID 26297806, HeLa and U2OS S-phase centrosomes. Transfer
CEP72/SPAG5 dependence of CDK5RAP2 localization and downstream
CEP152 enrichment. Use the pre-existing CEP63-positive parent stock
as a permissive destination, without assuming CEP63 arrives first
in vivo. Exclude metaphase Astrin-SKAP and direct CEP72:CEP152 binding.

Replace centrosomal CDK5RAP2 preload with mobile input. Compare
CEP152 partition between parental sites and deuterosomes at matched
CEP63 in the optional shared-capacity scenario. One satellite set
and scaffold travel per trip. Every parental recruitment removes
one free CEP152 until the ordinary growth step returns it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep152 import site, cep152, occupied
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrrk1 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteDelivery(Component):
    source = (
        "Use an effective CEP72/SPAG5 satellite unit. Assume 1 T "
        "encounter at unit input and 1 T localization. Model a "
        "parental recruitment increment matching basal capture at "
        "1 U localized scaffold, with WDR62 permissive."
    )
    satellite: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    parent: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    arrival = parameter(1 / T, nonnegative=True)
    gain = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=load * satellite * mobile,
                    per_cycle=[move(1, mobile, transit), spend(1, satellite)])
    deposit = cycle(rate=arrival * transit, per_cycle=[move(1, transit, local), form(1, satellite)])
    position = cycle(rate=gain * local * available * parent,
                     per_cycle=[move(1, parent, growing), spend(1, available)], publish_extent=True)


satellite, mobile, transit = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cep72_spag5_satellite_sets", "mobile_cdk5rap2", "cep72_spag5_cdk5rap2_transit",
))
parts: tuple[Component, ...] = (
    Access(pool=site).named("cep63_parent_access"),
    Access(pool=mobile).named("mobile_cdk5rap2_access"),
    Access(pool=satellite).named("cep72_spag5_satellite_access"),
    SatelliteDelivery(satellite=satellite, mobile=mobile, transit=transit, local=scaffold,
                      available=cep152, parent=site, growing=occupied),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

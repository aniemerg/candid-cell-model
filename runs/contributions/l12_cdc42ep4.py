"""Q9H3Q1. doi:10.1038/ncomms10090 links mouse Bergmann glial
CDC42EP4/septin scaffolds to local GLAST positioning and glutamate
clearance. Transfer to an optional human glial pulse. Hepatocyte
total copies do not calibrate this local scaffold. Keep the shared
EAAT1 kinetics and distinguish substrate exposure by location.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_eaat1 import carrier, Uptake, pools
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cdc42ep3 import rod
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlialContact(TransContact):
    source = (
        "Assume one CDC42EP4 per representative SEPT2/6/7 hexamer "
        "and one EAAT1 site equivalent per scaffold. Borrow BORG2 "
        "1 T encounter at unit partners and 2 T residence. Only "
        "unanchored EAAT1 retires during the pulse."
    )


class Spillover(Component):
    source = (
        "Assume local glutamate pulse disperses into a large initially "
        "dilute bath in 1 T. Use equal effective concentration scales "
        "and the same external ion pools in this short window."
    )
    local: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    escape = parameter(1 / T, nonnegative=True)
    spread = flow(source=local, target=bath, rate=escape * local, publish_total=True)


free, scaffold, held, local = (cell.stock(cytosol, label, U) for label in (
    "glial_cdc42ep4", "sept267_cdc42ep4", "perisynaptic_eaat1_sept267_cdc42ep4",
    "perisynaptic_glutamate_boundary",
))
parts: tuple[Component, ...] = (
    GlialContact(receptor=free, sites=rod, occupied=scaffold).named("glial_septin_capture"),
    GlialContact(receptor=scaffold, sites=carrier, occupied=held).named("glial_eaat1_capture"),
    # TC10-GTP in l02_rhoq_borg4 also draws on free CDC42EP4.
    Access(pool=free).named("glial_cdc42ep4_access"),
    Access(pool=scaffold).named("cdc42ep4_scaffold_access"),
    Access(pool=carrier).named("mobile_eaat1_access"),
    Access(pool=local).named("perisynaptic_glutamate_access"),
    Spillover(local=local, bath=pools.outside),
    Uptake(carrier=held, bath=local, inside=pools.glutamate, no=pools.sodium_out,
           ni=pools.sodium_in, ko=pools.potassium_out, ki=pools.potassium_in,
           ho=pools.h_out, hi=pools.h_in).named("perisynaptic_eaat1"),
)
# Replace bath input with local pulse and compare spillover at equal
# EAAT1. Local depletion equals escape plus uptake, with 3 Na per entry.
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, scaffold, held, local)}

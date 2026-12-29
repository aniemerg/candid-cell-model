"""Rab11-bound myosin Va carries endosomal GluA1 to the surface on a calcium cue.

At a matched endosomal GluA1 pulse vary Rab11B-GTP, myosin Va or
exchangeable calcium. Compare surface GluA1 with its sodium and calcium
entry, the PRRT1 return, and the Rab11B-myosin Va left for generic
recycling. Each loaded unit holds one receptor and one Rab11B-myosin Va
pair, which returns on delivery. One pooled ATP unit per delivery.
Count loaded receptors in the GluA1 total. Silent without calcium or
the GluA1 cohort. Implemented without execution. No behavior here has
been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l08_gria1 import internal, surface
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab11b import bound as motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpineMotorDelivery(Component):
    source = (
        "R-HSA-416320. PMID 18311135 (measured, rat hippocampus): "
        "myosin Va binds AMPA receptors through its cargo-binding "
        "domain, active GTP-bound Rab11 enhances the contact, and "
        "myosin Va carries GluR1 receptors from the dendritic shaft "
        "into spines when CaMKII triggers it. It is needed for "
        "long-term potentiation, not for basal transmission or "
        "constitutive GluR2 traffic. Use the l11_rab11b Rab11B-GTP "
        "pair with MYO5A as the carrier, assuming Rab11 paralogs act "
        "alike, and the l08_gria1 endosomal and surface homomers as "
        "source and destination. CaMKII is not a stock. Exchangeable "
        "cytosolic calcium stands in for its activation with an "
        "assumed 1 U midpoint, read and not consumed, so the route is "
        "off at rest and the PRRT1 and basal returns of l12_prrt1 "
        "carry basal traffic. Borrow l01_myo5a_akt 1/(U T) loading "
        "and 1/(U² T) actin and ATP dependent transit, and assume "
        "0.5/T unproductive unloading. TARP and PSD-95 anchoring "
        "after arrival is not added for this cohort."
    )
    motor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * motor * cargo * signal / (midpoint + signal),
                 per_cycle=[move(1, cargo, loaded), spend(1, motor)])
    unload = cycle(rate=escape * loaded, per_cycle=[move(1, loaded, cargo), form(1, motor)])
    arrive = cycle(rate=transit * loaded * track * atp,
                   per_cycle=[move(1, loaded, surface), form(1, motor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


loaded = cell.stock(cytosol, "rab11b_myo5a_glua1", U)
parts: tuple[Component, ...] = (
    SpineMotorDelivery(motor=motor, cargo=internal, loaded=loaded, surface=surface,
                       signal=calcium, track=filament, atp=atp_c, adp=adp_c,
                       pi=phosphate_c).named("l11_myo5a_glua1_delivery"),
)
start: dict[Stock, Quantity] = {loaded: 0 * U}

"""AP2 sigma-dependent CaSR uptake and subsequent GNAQ exchange.
Compare PLC input and KIAA0319 departure at equal mature AP2 necks.
Count one activated receptor dimer throughout and one complete neck
including AP2S1 in captured. The AP2 patch follows GAPVD1 independently.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l08_ap1b import lattice
from runs.contributions.l09_mrgprx4 import resting, active, signal
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_aak1 import neck, bud, amph, dynamin, membrane
from runs.contributions.l11_gapvd1 import coated
from runs.contributions.l11_kiaa0319 import DirectSelection
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SigmaSelection(DirectSelection):
    source = (
        "PMID 23222959 and PMC12159506 CaSR dileucine recognition by "
        "AP2 sigma. Use assembled AP2 including l11_ap2a2 supply. "
        "Select one accessible dimer per mature AMPH-DNM1 neck in "
        "a coexpressing cell. Borrow KIAA0319 unit-input capture, 2 T "
        "escape and one representative GTP for scission."
    )


class EndosomalCalciumSensor(Component):
    source = (
        "PMC12159506 internalized CaSR Gq/11 signaling. Select GNAQ "
        "and model the endosomal increment only. Assume permissive "
        "luminal calcium throughout a short activated dimer pulse, "
        "1 T transit after scission and rapid access to the common "
        "GNAQ pool with CCKBR exchange scale. No extra calcium transport."
    )
    entered: Stock = reads_amount(U)
    signaling: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    deliver = flow(source=entered, target=signaling, rate=transit * entered)
    exchange = cycle(rate=signal.activation * signaling * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)


surface, captured, entered, signaling = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "surface_active_casr_dimer", "ap2s1_neck_casr", "internal_casr_dimer", "endosomal_active_casr_dimer",
    )
)
parts: tuple[Component, ...] = (
    SigmaSelection(surface=surface, pit=neck, captured=captured, internal=entered, membrane=bud,
                   patch=coated, epsin=membrane, coat=lattice, adaptor=amph, team=dynamin,
                   donor=gtp, released=gdp, pi=phosphate_c),
    EndosomalCalciumSensor(entered=entered, signaling=signaling, resting=resting, active=active,
                           donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

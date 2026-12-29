"""Optional cardiac mAKAP targeting of PKA to resting RyR2.

Compare DyadPulse.release for equal Cav1.2, SR filling and active PKA
with and without SR AKAP6. Include sensitized tetramers in the ready
count and one pending phosphate per sensitized channel. Both paths
feed the same opening, discharge, inactivation and recovery machinery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l03_pkig import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_cav12 import calcium, conducting, ready, open_ryr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LocalSensitization(Component):
    source = (
        "Q13023 PMID 10830164 cardiac RyR2-mAKAP-PKA complex. PMC6363414 "
        "mouse cardiomyocytes, Ser2030 contribution to adrenergic gain "
        "at matched loading and trigger. Assume rapid RII anchoring with "
        "half localization at 1 U stable SR scaffold. One effective mark "
        "per tetramer at up to 1/T per U active kinase. Assume 1.5 times "
        "DyadPulse coupling and rapid local phosphatase reset on opening. "
        "Allow combined unit trigger and kinase demand at 3/T."
    )
    anchor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    trigger: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    limit = parameter(3 / T, nonnegative=True)
    access = share(resting, capacity=limit * resting, grant=proportional)
    marking = parameter(1 / (U * T), nonnegative=True)
    gain = parameter(3 / (U * U * T), nonnegative=True)
    mark = cycle(rate=marking * kinase * resting * anchor / (half + anchor) * atp / (half + atp),
                 per_cycle=[move(1, atp, adp), move(1, resting, primed)])
    activate = cycle(rate=gain * trigger * ca * primed,
                     per_cycle=[move(1, primed, opened), form(1, pi)], publish_extent=True)


anchor = cell.stock(cytosol, "sr_akap6_sites", U)
primed = cell.stock(cytosol, "sr_ryr2_s2030_ready", U)
parts: tuple[Component, ...] = (
    LocalSensitization(anchor=anchor, kinase=active, atp=atp_c, adp=adp_c, pi=phosphate_c,
                       resting=ready, primed=primed, trigger=conducting, ca=calcium, opened=open_ryr),
)
start: dict[Stock, Quantity] = {anchor: 0 * U, primed: 0 * U}

"""Human-GEM 2.2.0 MAR05368 (CC BY 4.0), O75521.
Start from the peroxisomal C20 product of n-6 DPA shortening.
After one ACOX1 turn, ECI2 redirects 3Z,6Z,9Z,12Z C18 to
the 2E,6Z,9Z,12Z hydration substrate already supplied from
gamma-linolenate. Compare C16:3 delivery to DECR2 across ECI2
availability. C20 to C16 yields two acetyl, two NADH but only
one peroxide. Use dilute C26 rates for the first turn.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_eci2 import CisEntry, isomerase
from runs.contributions.l06_c26 import px, turn
from runs.contributions.l06_px_n6_c22 import c20
from runs.contributions.l10_perox_gla import intermediates as gla
from runs.nuclear_inventory import cell


class ArachidonateShift(CisEntry):
    source = (
        "MAR05368 PMID 10419495. Assume ECI2 handles this 3Z "
        "substrate at 1/T at unit enzyme as for octenoyl, "
        "without moving the remaining distal bonds."
    )


cis = cell.stock(px.peroxisome, "cis_3_6_9_12_octadecatetraenoyl_coa", U)
steps, intermediates = turn("20_4_n6", c20, cis)
parts: tuple[Component, ...] = (
    *steps, ArachidonateShift(cis=cis, enzyme=isomerase, common=gla[0]),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cis, *intermediates)}

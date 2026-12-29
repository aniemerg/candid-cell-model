"""At matched AMP compare FH substrate availability during an ASL
pulse with reverse ADSL on/off. Existing l12_impdh1 supplies ADSL
and cleaves adenylosuccinate. Count fumarate plus adenylosuccinate,
and AMP plus adenylosuccinate, in the two directional extents.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_paics import aicar, saicar
from runs.contributions.l12_impdh1 import adsl, fumarate, intermediate


class AdenylosuccinateReturn(Component):
    source = (
        "P30566 Human-GEM MAR04412 and MAR04812. Modern human ADSL reverse "
        "reaction PMC6301967 Fig 5b, noncooperative fumarate Km "
        "66 micromolar. Assume 100 micromolar/U, independent 1 U AMP "
        "midpoint and 1/T saturation scale matching unit-input forward "
        "cleavage. Specific activity 2.4 micromol/min/mg lacks U/T "
        "conversion. Separate pulse laws do not fix equilibrium."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(0.66 * U, within=(0.001, 1000))
    add = cycle(
        rate=turnover * enzyme * acid / (km + acid) * nucleotide / (1 * U + nucleotide + competitor),
        per_cycle=[spend(1, acid), move(1, nucleotide, product)], publish_extent=True,
    )


# PMID 1872474 supports the common enzyme, not identical kinetics.
# Assume shared fumarate and competing purine occupancy. ASL-derived
# fumarate can divert AICAR from ATIC, retaining the ribotide in SAICAR.
route = AdenylosuccinateReturn(enzyme=adsl, acid=fumarate, nucleotide=amp, product=intermediate,
                               competitor=aicar).named("adsl_amp_return")
second = AdenylosuccinateReturn(enzyme=adsl, acid=fumarate, nucleotide=aicar, product=saicar,
                                competitor=amp).named("adsl_aicar_return")
parts: tuple[Component, ...] = (route, second, Access(pool=aicar).named("cytosolic_aicar_access"))
start: dict[Stock, Quantity] = {}

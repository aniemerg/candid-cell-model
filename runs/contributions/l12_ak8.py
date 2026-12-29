"""Q96MA6 RHEA:12973. Optional soluble AK8 in a ciliated cell.

PMID 21080915 Table 2, recombinant human AK8 with ATP donor, HPLC.
AMP Km 4.1 micromolar, Vmax 2400 pmol/min/microgram. The 630 micromolar
value is for dAMP. Use only the AMP affinity with local scale 1 mM/U,
giving 0.0041 U. Protein mass per modeled U is unknown. Vmax is not
multiplied by an additional enzyme concentration.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdenylateBuffer(Component):
    source = (
        "Assume buffered Mg and shared reversible rate denominator. "
        "At high ATP and negligible ADP recover AMP Michaelis kinetics. "
        "Choose 1 U ATP half-scale, illustrative unit equilibrium ratio "
        "ADP squared over AMP times ATP, and 0.3/T turnover so saturated "
        "forward ADP production matches pump demand at unit inputs. "
        "The two gross requests share a single catalytic capacity."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    half = parameter(0.0041 * U, within=(0.00001, 100))
    donor = parameter(1 * U, within=(0.001, 100))
    turnover = parameter(0.3 / T, nonnegative=True)
    _scale = turnover * enzyme / ((half + mono) * (donor + tri) + di * di)
    forward = cycle(rate=_scale * mono * tri,
                    per_cycle=[spend(1, mono), spend(1, tri), form(2, di)], publish_extent=True)
    reverse = cycle(rate=_scale * di * di,
                    per_cycle=[spend(2, di), form(1, mono), form(1, tri)], publish_extent=True)


active = cell.stock(cytosol, "active_soluble_ak8", U)
reaction = AdenylateBuffer(enzyme=active, mono=amp, di=adp_c, tri=atp_c)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0 * U / T, source="Conditional soluble AK8 pulse only."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from motile arm cohort."),
)
# Compare AMPK-dependent GYS1 inhibition across AK8 inputs. Both total
# adenylates and 3 ATP + 2 ADP + AMP are unchanged by either direction.
start: dict[Stock, Quantity] = {active: 0 * U}

"""Conditional nuclear KDM6B turnover of the shared terminal H3K27 mark.

R-HSA-5661121 uses precursor K28. Select JMJD3 from title and
PMID 17713478 human me3 result. Do not extend KDM7A dimethyl
evidence to me3. As in UTY, consider terminal mark trimethyl in
this comparison. Leave baseline KDM6A lumped.

Move 0.5 U from unmarked to marked and compare 0 vs 0.25 U JMJD3.
Follow CDYL2 occupancy and AEBP2 restoration from me2. Each loss
retains the site in a lower methyl state and consumes one O2 and
one ketoacid for one formaldehyde, CO2 and succinate. Assume rapid
exchange, buffered Fe(II), competing sites and no me1 oxidation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import protein_turnover as pt
from runs.contributions import l03_bbox1 as carbon
from runs.contributions.l07_aebp2 import me1, me2
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell, marked, nucleus


class Jmjd3Loss(Component):
    source = (
        "10.1038/ncomms11974 Table 1 KDM6B K27me3 peptide apparent Km "
        "6.7 µM and kcat 0.0117/s. Borrow Km ratio to PHF8 plain K9 "
        "(134 µM per illustrative U, l07_kdm7a). Assume equal me2 "
        "kinetics from R-HSA-4754187 specificity. Use UTY 0.3/T scale "
        "and 1 U cosubstrate midpoints since T has no seconds mapping."
    )
    enzyme: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / T, nonnegative=True)
    half = parameter((6.7 / 134) * U, within=(0.001, 1000))
    _scale = (activity * enzyme / (half + tri + di)
              * keto / (1 * U + keto) * oxygen / (1 * U + oxygen))
    first = cycle(rate=_scale * tri,
                  per_cycle=[move(1, tri, di), move(1, keto, succinate),
                             spend(1, oxygen), form(1, gas), form(1, released)],
                  publish_extent=True)
    second = cycle(rate=_scale * di,
                   per_cycle=[move(1, di, mono), move(1, keto, succinate),
                              spend(1, oxygen), form(1, gas), form(1, released)],
                   publish_extent=True)


active = cell.stock(nucleus, "active_kdm6b", U)
released = cell.stock(nucleus, "jmjd3_formaldehyde", U)
start: dict[Stock, Quantity] = {active: 0 * U, released: 0 * U}
parts: tuple[Component, ...] = (
    Jmjd3Loss(enzyme=active, tri=marked, di=me2, mono=me1, oxygen=oxygen,
              keto=carbon.keto, succinate=carbon.succinate, gas=carbon.gas, released=released),
    pt.synthesis(active, 0 * U / T, source="Optional JMJD3-positive context."),
    pt.degradation(active, 0.25 / T, source="Borrow KDM6A illustrative 4 T lifetime."),
)

"""P56746 PMID 31188544. PMC7013606, mouse small intestine,
paracellular sodium recycling during nutrient uptake. Treat the
SGLT1 bath as luminal and a separate finite aliquot as interstitial.
No direct cytosolic flux through CLDN15. The common sodium pump
also faces the shared bath, so use a pump-free short comparison
for this polarity assignment. No full transepithelial cycle implied.

Compare net SGLT1 uptake with equal low luminal sodium and higher
interstitial sodium. Sum sodium in both baths and cytosol, and
include two inward Na per glucose imported by SGLT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_tjp1 import docked, linked
from runs.contributions.l10_nak import sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ParacellularReturn(Component):
    source = (
        "Count competent CLDN15 pore equivalents with opposing strand "
        "available. Assume junctional TJP1 proxies strand organization "
        "with 0.5 U midpoint, no sequestration. Borrow CLDN16/19 equal "
        "volume zero-voltage permeability. Leave the measured intestinal "
        "voltage contribution outside this gradient-only comparison."
    )
    channels: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    linked: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    serosa: Stock = reads_amount(U)
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    _supported = (docked + linked) / (0.5 * U + docked + linked)
    _rate = permeability * channels * _supported
    recycle = flow(source=serosa, target=lumen, rate=_rate * serosa, publish_total=True)
    reverse = flow(source=lumen, target=serosa, rate=_rate * lumen, publish_total=True)


channels = cell.stock(cytosol, "intestinal_cldn15_pores", U)
serosa = cell.stock(cytosol, "intestinal_interstitial_sodium", U)
route = ParacellularReturn(channels=channels, docked=docked, linked=linked,
                           lumen=sodium_out, serosa=serosa)
parts: tuple[Component, ...] = (
    route,
    synthesis(channels, 0 * U / T, source="Optional intestinal junction pulse."),
    degradation(channels, 0.1 / T, source="Borrow SGLT1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {channels: 0 * U, serosa: 3 * U}

"""NHE9 and NHE6 draw on overlapping recycling-endosome gradients.

For the overlapping membrane fraction compare net NHE6 exchange and
Na/K pump demand as NHE9 varies. Sum sodium on both faces, and proton
equivalents separately. Keep degradative ClC-6 endosomes distinct.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import sodium_in
from runs.contributions.l11_nhe6 import sodium, protons
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RecyclingExchange(Component):
    source = (
        "Q8IVB4 RHEA:29419, PMID 15522866 human late recycling "
        "endosomes with partial overlap between isoforms. PMC7737618 "
        "reconstituted mammalian NHE9 supports proton efflux. Assume "
        "rapid ion mixing in this shared fraction. Borrow NHE6 effective "
        "13 U Na and 1 U acid scales, 1/T maximal turnover and shared "
        "1/T lumen access. Sodium access already defined by NHE6."
    )
    enzyme: Stock = reads_amount(U)
    cyt_na: Stock = reads_amount(U)
    lum_na: Stock = reads_amount(U)
    cyt_h: Stock = reads_amount(U)
    lum_h: Stock = reads_amount(U)
    half = parameter(13 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    limit = parameter(1 / T, nonnegative=True)
    access = share(lum_h, capacity=limit * lum_h, grant=proportional)
    _rate = turnover * enzyme / ((half + cyt_na + lum_na) * (cyt_h + lum_h + 1 * U))
    load = cycle(rate=_rate * cyt_na * lum_h,
                 per_cycle=[move(1, cyt_na, lum_na), move(1, lum_h, cyt_h)], publish_extent=True)
    reverse = cycle(rate=_rate * lum_na * cyt_h,
                    per_cycle=[move(1, lum_na, cyt_na), move(1, cyt_h, lum_h)], publish_extent=True)


active = cell.stock(cytosol, "recycling_endosome_active_nhe9", U)
parts: tuple[Component, ...] = (
    RecyclingExchange(enzyme=active, cyt_na=sodium_in, lum_na=sodium, cyt_h=h_in, lum_h=protons),
    synthesis(active, 0 * U / T, source="Conditional NHE9 pulse in overlapping recycling compartment."),
    degradation(active, 0.1 / T, source="Borrow NHE6 10 T mean residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

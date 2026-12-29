"""SLC4A10 Q6U841. In chloride-containing medium human NBCn2
expressed in oocytes showed electroneutral base uptake with chloride
self-exchange and no net chloride efflux (PMID 18319254). Select 1:1
Na:HCO3 in this regime. Omit isotope exchange, invisible to the stock
balance. Leave the chloride-free RHEA:72739 mode outside this regime.

At matched Na entry compare base available to AE3 and chloride left
for KCC2 with NDCBE. Only one base equivalent follows each Na here.
Track both sides, including carbonic anhydrase production.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_slc4a7 import outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SodiumBase(Component):
    source = (
        "Borrow NDCBE 3 U Na, 1 U bicarbonate scales and symmetric "
        "turnover ceiling 1/T. Assume equal reference volumes, rapid "
        "loading and competition between fully occupied orientations."
    )
    carrier: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    bi: Stock = reads_amount(U)
    bo: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _rate = turnover * carrier / (3 * U * U + no * bo + ni * bi)
    uptake = cycle(rate=_rate * no * bo,
                   per_cycle=[move(1, no, ni), move(1, bo, bi)], publish_extent=True)
    reverse = cycle(rate=_rate * ni * bi,
                    per_cycle=[move(1, ni, no), move(1, bi, bo)], publish_extent=True)


active = cell.stock(cytosol, "surface_nbcn2", U)
route = SodiumBase(carrier=active, ni=sodium_in, no=sodium_out, bi=bicarbonate, bo=outside)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional NBCn2 delivery."),
    degradation(active, 0.1 / T, source="Borrow NBCn1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

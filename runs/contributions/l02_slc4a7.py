"""Reversible NBCn1 connects the sodium pump to bicarbonate availability.

Q9Y6M7 GO:0008510. Choi et al. doi:10.1038/35014615 report
electroneutral bicarbonate transport in oocytes expressing rat NBCn1.
Assume 1:1 coupling for human SLC4A7 and omit the independent Na
conductance. Use the bicarbonate amount as available base equivalents.
Protons remain buffered as in l11_aqp6, so pH is unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_aqp6 import bicarbonate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BaseExchange(Component):
    source = (
        "Assume equal effective volumes and ideal dilute activities. Equal "
        "forward and reverse coefficients give zero requested net transfer "
        "at equal ion products. Choose 0.5/T base turnover at 3 U sodium "
        "and 1 U carrier before existing proportional allocations."
    )
    carrier: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    base_i: Stock = reads_amount(U)
    base_o: Stock = reads_amount(U)
    activity = parameter(1 / (6 * U * U * T), nonnegative=True)
    # One outward bath for NBCn1 and DRA. Allow up to twice the
    # reference inward turnover per T, shared across both sinks.
    limit = parameter(1 / T, nonnegative=True)
    access = share(base_o, capacity=limit * base_o, grant=proportional)
    inward = cycle(rate=activity * carrier * na_o * base_o,
                   per_cycle=[move(1, na_o, na_i), move(1, base_o, base_i)], publish_extent=True)
    outward = cycle(rate=activity * carrier * na_i * base_i,
                    per_cycle=[move(1, na_i, na_o), move(1, base_i, base_o)], publish_extent=True)


carrier = cell.stock(cytosol, "surface_slc4a7", U)
outside = cell.stock(cytosol, "bicarbonate_outside", U)
route = BaseExchange(carrier=carrier, na_i=sodium_in, na_o=sodium_out, base_i=bicarbonate, base_o=outside).named("slc4a7_baseexchange")
parts: tuple[Component, ...] = (
    route,
    # The bath bicarbonate is drawn by CA IV dehydration, the AE3 and
    # AE4 exchangers, CA IX and CA XII and now the band 3 metabolon of
    # l08_slc4a1_metabolon, and had no allocation. The owner adds one.
    Access(pool=outside).named("bicarbonate_outside_access"),
    synthesis(carrier, 0.1 * U / T, source="Assume balanced insertion at 1 U."),
    degradation(carrier, 0.1 / T, source="Borrow the sodium pump illustrative 10 T residence."),
)
# At fixed sodium total shift 1 U outward and compare CAD consumption
# with equal bicarbonate input. Net inward Na via NBCn1 equals outside base loss.
start: dict[Stock, Quantity] = {carrier: 1 * U, outside: 1 * U}

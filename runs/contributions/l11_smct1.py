"""Optional extracellular pyruvate pulse shares Na with the pump and feeds PDH."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PyruvateSymport(Component):
    source = (
        "Q8N695 rows 543746-9 (IDA pyruvate transport), GO:0140161. "
        "Borrow 2 Na per substrate from human SMCT1 ketone transport "
        "(doi:10.1111/j.1471-4159.2006.03878.x). Pyruvate coupling is "
        "assumed, substrate dependence remains possible. Restrict to a "
        "short inward drive with voltage implicit. Low occupancy product "
        "of two Na factors, scaled to 0.45/T at 3 U outside Na and unit "
        "surface protein, initially requesting under one Na U/T per U cargo."
    )
    transporter: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    activity = parameter(0.05 / (U * U * U * T), nonnegative=True)
    import_pair = cycle(
        rate=activity * transporter * na_o * na_o * outside,
        per_cycle=[move(2, na_o, na_i), move(1, outside, cyt)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "surface_slc5a8", U)
outside = cell.stock(cytosol, "pyruvate_outside", U)
entry = PyruvateSymport(
    transporter=active, na_o=sodium_out, na_i=sodium_in, outside=outside, cyt=pyruvate,
)
supply = synthesis(active, 0.05 * U / T, source="Assume net maturation maintains one surface U.")
loss = degradation(active, 0.05 / T, source="Synthetic 20 T lifetime exceeds uptake time.")
parts: tuple[Component, ...] = (entry, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, outside: 0 * U}

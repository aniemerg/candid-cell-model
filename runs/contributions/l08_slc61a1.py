"""Q6N075. Human MoT2 in yeast, PMID 21464289 Fig S7B.
Use apparent uptake Km 546 ± 54 nM as a proxy for surface SLC61A1.
At an illustrative 1 µM/U in the trace-metal bath, Km is 0.546 U.
Counterion and coupling unresolved. Model short inward uptake with
permissive external conditions and no inferred sodium or proton cost.

Compare gephyrin insertion with equal extracellular molybdate and
MPT, varying surface sites. Uptake conserves bath plus free cytosolic
Mo. Each gephyrin insertion removes one Mo from this sum, now tracked
in cofactor or newly loaded SUOX sites.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_gphn import metal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MolybdateEntry(Component):
    source = (
        "Assume one Mo per molybdate and saturated 1/T turnover to "
        "match unit gephyrin at unit intermediate and metal. Use only "
        "a single-substrate pulse with negligible backflux."
    )
    surface: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    km = parameter(0.546 * U, within=(0.001, 1000))
    maximum = parameter(1 / T, nonnegative=True)
    uptake = flow(source=bath, target=cyt, rate=maximum * surface * bath / (km + bath),
                  publish_total=True)


carrier = cell.stock(cytosol, "surface_slc61a1", U)
outside = cell.stock(cytosol, "molybdate_outside", U)
route = MolybdateEntry(surface=carrier, bath=outside, cyt=metal)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional mature surface pulse."),
    degradation(carrier, 0.05 / T, source="Borrow gephyrin 20 T lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}

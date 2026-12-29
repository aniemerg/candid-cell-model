"""MAR06248. PMID 22201122 human OATP2B1 in oocytes gave
two uptake components with apparent Km 0.10 and 29.9 µM and
Vmax 14.1 and 995 fmol/min/oocyte. Preserve the capacity ratio
and use the OATP5A1 bath convention of 100 µM/U. Keep pH fixed
and omit backflow over the initial uptake interval.

In a conditional shared surface pulse compare ABCC11 export
and OATP5A1 tyrosine delivery as intact estrone sulfate is
recaptured. Count the ester across both free pools. No sulfate
cleavage or direct ATP expenditure for uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_oatp5a1 import external, internal
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EstroneUptake(Component):
    source = (
        "Two apparent modes per site cohort. Assume total maximal "
        "turnover 1/T as for OATP5A1 and buffered counterions."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    high = parameter(0.001 * U, within=(0.00001, 1000))
    low = parameter(0.299 * U, within=(0.00001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _fraction = ((14.1 / 1009.1) * bath / (high + bath)
                 + (995 / 1009.1) * bath / (low + bath))
    uptake = flow(source=bath, target=free, rate=turnover * carrier * _fraction, publish_total=True)


active = cell.stock(cytosol, "surface_slco2b1", U)
parts: tuple[Component, ...] = (
    EstroneUptake(carrier=active, bath=external, free=internal),
    Access(pool=external).named("outside_estrone_sulfate_access"),
    synthesis(active, 0 * U / T, source="Optional surface OATP2B1 delivery."),
    degradation(active, 0.1 / T, source="Borrow OATP5A1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

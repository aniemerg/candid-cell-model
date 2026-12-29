"""MAR06248. PMID 22201122 human OATP2B1 in oocytes gave
two uptake components with apparent Km 0.10 and 29.9 µM and
Vmax 14.1 and 995 fmol/min/oocyte. Preserve the capacity ratio
and use the OATP5A1 bath convention of 100 µM/U. Keep pH fixed
and omit backflow over the initial uptake interval.

MAR06249. PMID 18501590, recombinant OATP2B1 in HEK293,
DHEA-S Km >200 µM, roughly tenfold OAT4's 29 µM. Use 290 µM
as illustrative midpoint, competing only in the low-affinity
mode with equal maximum. Assume net 1/T ER access under an STS
sink. Leave the ER transporter unidentified. Compare DHEA
release as estrone sulfate rises. Follow intact DHEA-S through
bath, cytosol and ER, with one sulfate per cleavage.

In a conditional shared surface pulse compare ABCC11 export
and OATP5A1 tyrosine delivery as intact estrone sulfate is
recaptured. Count the ester across both free pools. No sulfate
cleavage or direct ATP expenditure for uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_oatp5a1 import external, internal
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_sts import substrate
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
    donor: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    kd = parameter(2.9 * U, within=(0.001, 1000))
    access = parameter(1 / T, nonnegative=True)
    high = parameter(0.001 * U, within=(0.00001, 1000))
    low = parameter(0.299 * U, within=(0.00001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    _available = (995 / 1009.1) / (1 + bath / low + donor / kd)
    take_dhea_s = flow(source=donor, target=cyt,
                       rate=turnover * carrier * _available * donor / kd, publish_total=True)
    deliver = flow(source=cyt, target=lumen, rate=access * cyt, publish_total=True)
    _fraction = ((14.1 / 1009.1) * bath / (high + bath)
                 + _available * bath / low)
    uptake = flow(source=bath, target=free, rate=turnover * carrier * _fraction, publish_total=True)


outside = cell.stock(cytosol, "outside_dhea_sulfate", U)
dheas = cell.stock(cytosol, "dhea_sulfate", U)
active = cell.stock(cytosol, "surface_slco2b1", U)
parts: tuple[Component, ...] = (
    EstroneUptake(carrier=active, bath=external, free=internal, donor=outside, cyt=dheas, lumen=substrate),
    Access(pool=external).named("outside_estrone_sulfate_access"),
    synthesis(active, 0 * U / T, source="Optional surface OATP2B1 delivery."),
    degradation(active, 0.1 / T, source="Borrow OATP5A1 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, outside: 0 * U, dheas: 0 * U}

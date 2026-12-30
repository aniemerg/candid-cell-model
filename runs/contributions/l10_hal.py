"""Human-GEM MAR04437. Optional hepatic histidine breakdown.

SNAT3 and SNAT5 histidine can supply HAL in competition with
HARS1. Transfer its amino nitrogen to the ammonium pool used by
GLUL. UROC1 retains the remaining two nitrogens and six carbons
for AMDHD1 and then FTCD. Assume rapid proton exchange and hydration
towards AMDHD1 during initial low product supply.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_amdhd1 import substrate
from runs.contributions.l11_carns1 import his
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HistidineDrain(Component):
    source = (
        "P42357 RHEA:21233 and UniProt Q96N76 EC 4.2.1.49. Use mature "
        "HAL and cofactor-loaded UROC1 with buffered water. Assume dilute "
        "1/(U T) rates from AMDHD1. No conversion of hepatocyte protein "
        "copy counts or half-lives into active sites or model time."
    )
    lyase: Stock = reads_amount(U)
    hydratase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    hydration = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=cleavage * lyase * amino,
                    per_cycle=[move(1, amino, acid), form(1, nitrogen)], publish_extent=True)
    hydrate = flow(source=acid, target=product, rate=hydration * hydratase * acid, publish_total=True)


hal = cell.stock(cytosol, "mature_hal", U)
uroc1 = cell.stock(cytosol, "active_uroc1", U)
urocanate = cell.stock(cytosol, "trans_urocanate", U)
route = HistidineDrain(lyase=hal, hydratase=uroc1, amino=his, nitrogen=ammonium,
                       acid=urocanate, product=substrate)
parts: tuple[Component, ...] = (
    route,
    *(p for e in (hal, uroc1) for p in (
        synthesis(e, 0 * U / T, source="Optional hepatic pulse without ongoing expression."),
        degradation(e, 0.05 / T, source="Assume 20 T active lifetime as for CBS."),
    )),
)
start: dict[Stock, Quantity] = {hal: 0 * U, uroc1: 0 * U, urocanate: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_hal = measured_lifetime("HAL", hal)
parts = life_hal.renew(parts)
start.update(life_hal.start)

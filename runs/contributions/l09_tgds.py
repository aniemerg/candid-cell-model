"""TGDS consumes shared luminal UDP-glucose to rescue a UXS1 cohort.

R03 O95455 GO:0050377. Human enzyme and HAP1/293T studies
doi:10.1038/s41586-025-09397-x distinguish enzyme rescue from direct
UDP-xylose production. UXS1-bound NADH reduces the 4-keto sugar,
regenerating bound NAD+. Track a finite stalled cohort in a low NAD+
scenario. Hold newly rescued enzyme active for the remaining pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_uggt2 import donor
from runs.contributions.l01_has1 import uronate
from runs.contributions.l03_dystroglycan import golgi_stock, xylose
from runs.nuclear_inventory import cell
from runs.expression_inventory import cytosol
from runs.protein_turnover import synthesis, degradation


class SugarRescue(Component):
    source = (
        "Human TGDS Km about 60 micromolar UDP-glucose. Assume this "
        "corresponds to 1 U for a sensitivity case, with turnover 1/T. "
        "Pool ER to Golgi delivery, including UDP-glucuronate supply as "
        "in l05_chsy1. Assume 1 U/T rescue and decarboxylation at unit "
        "inputs. Bound cofactor does not debit free cytosolic NAD."
    )
    enzyme: Stock = reads_amount(U)
    glucose: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    glucuronate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.0001, 10000))
    turnover = parameter(1 / T, nonnegative=True)
    activation = parameter(1 / (U * T), nonnegative=True)
    synthesis_rate = parameter(1 / (U * T), nonnegative=True)
    dehydrate = cycle(rate=turnover * enzyme * glucose / (glucose + half),
                      per_cycle=[spend(1, glucose), form(1, keto)])
    rescue = cycle(rate=activation * stalled * keto,
                   per_cycle=[spend(1, stalled), spend(1, keto), form(1, active), form(1, reduced)],
                   publish_extent=True)
    convert = cycle(rate=synthesis_rate * active * glucuronate,
                    per_cycle=[spend(1, glucuronate), form(1, product), form(1, gas)],
                    publish_extent=True)


enzyme = cell.stock(cytosol, "er_luminal_tgds", U)
keto = golgi_stock("udp_4keto_6deoxyglucose")
reduced = golgi_stock("reduced_tgds_product")
stalled = golgi_stock("nadh_uxs1")
active = golgi_stock("nad_uxs1")
gas = golgi_stock("uxs1_co2")
route = SugarRescue(enzyme=enzyme, glucose=donor, keto=keto, reduced=reduced,
                    stalled=stalled, active=active, glucuronate=uronate, product=xylose, gas=gas)
parts: tuple[Component, ...] = (
    route,
    synthesis(enzyme, 0.2 * U / T, source="Match UGGT2 luminal supply."),
    degradation(enzyme, 0.2 / T, source="Borrow 5 T luminal lifetime."),
)
# Add stalled enzyme and glucuronate with luminal glucose. Active plus
# stalled is fixed. Each rescue consumes one keto sugar independently
# of the number of xylose molecules subsequently supplied to RXYLT1.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, keto: 0 * U, reduced: 0 * U, stalled: 0 * U, active: 0 * U, gas: 0 * U,
}

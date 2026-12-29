"""MAR12174. PMID 17058234 reports human liver and UGT1A3
apparent CDCA Km 10.6 and 18.6 micromolar respectively. Use the
latter at an assumed 1 micromolar/U and saturated donor to calibrate
capture as (escape + transfer)/Km. Assume rapid CDCA access to ER,
1/T escape, and bilirubin model 1/T transfer and 1 U donor midpoint.
CDCA-bound sites are protected from loss and unavailable for T4.
SLC35D1 supplies lumenal UDP-glucuronate. Each retained acyl
glucuronide diverts one CDCA from SULT2A1 and releases one UDP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l06_cdca import cdca
from runs.contributions.l08_thyroxine import ugt
from runs.contributions.l08_bilirubin import lumen, udp
from runs.contributions.l09_turnover import Access


class BileAcidGlucuronidation(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ugt: Stock = reads_amount(U)
    cdca: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    udp: Stock = reads_amount(U)
    escape = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    half = parameter(18.6 * U, within=(0.001, 1000))
    capture = cycle(rate=(escape + transfer) * ugt * cdca / half,
                    per_cycle=[spend(1, ugt), spend(1, cdca), form(1, held)])
    release = cycle(rate=escape * held,
                    per_cycle=[spend(1, held), form(1, ugt), form(1, cdca)])
    conjugate = cycle(rate=transfer * held * lumen / (1 * U + lumen),
                      per_cycle=[spend(1, held), spend(1, lumen), form(1, ugt),
                                 form(1, product), form(1, udp)], publish_extent=True)


held = cell.stock(cytosol, "er_ugt1a3_cdca", U)
product = cell.stock(cytosol, "er_cdca_24_glucuronide", U)
reaction = BileAcidGlucuronidation(
    held=held,
    product=product,
    ugt=ugt,
    cdca=cdca,
    lumen=lumen,
    udp=udp,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=ugt).named("free_ugt1a3_access"),
    Access(pool=held).named("ugt1a3_cdca_access"),
    Access(pool=cdca).named("cytosolic_cdca_access"),
)
start: dict[Stock, Quantity] = {
    held: 0 * U,
    product: 0 * U,
}

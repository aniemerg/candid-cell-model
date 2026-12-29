"""Human-GEM MAR04209. PMID 29191460 recombinant human E1a
displays approximately 49-fold higher catalytic efficiency with
2-oxoadipate than oxoglutarate, with common E2 and E3 partners.
Represent the minor branch without duplicating direct OGDH
turnover. Transfer to the succinyl DLST pool in l10_dlst.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_dhtkd1 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dlst import oxidized, acylated, alpha_ketoglutarate, co2
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MinorOxoglutarateCapture(Component):
    source = (
        "Scale the 1/T oxoadipate demand at unit substrate and arm "
        "by relative efficiency, assuming capture limits the dilute "
        "pulse. Use one T per unit accessible DLST for subsequent "
        "succinyl transfer. Bound ThDP remains with E1a throughout."
    )
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    arm: Stock = reads_amount(U)
    succinyl: Stock = reads_amount(U)
    k = parameter((1 / 49) / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=k * free * keto,
                    per_cycle=[move(1, free, loaded), spend(1, keto), form(1, gas)], publish_extent=True)
    release = cycle(rate=transfer * loaded * arm,
                    per_cycle=[move(1, loaded, free), move(1, arm, succinyl)], publish_extent=True)


loaded = cell.stock(matrix, "dhtkd1_3_carboxy_1_hydroxypropyl_thdp", U)
route = MinorOxoglutarateCapture(free=active, loaded=loaded, keto=alpha_ketoglutarate,
                                gas=co2, arm=oxidized, succinyl=acylated)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("dhtkd1_free_access"),
)
# At fixed 2-oxoadipate vary oxidized DLST. Slow transfer holds
# E1a away from glutaryl formation. Each capture yields CO2 and
# retains four carbons until transfer, with NADH only via DLD.
start: dict[Stock, Quantity] = {loaded: 0 * U}

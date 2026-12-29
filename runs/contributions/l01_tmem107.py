"""Q6UX40 and PMID 26595381. Extrapolate nematode TMEM107
dependence of MKS1 localization to an optional human cohort.
Assume TMEM107 operates in TMEM216-positive transition zones,
without inferring a direct interaction or assembly order. Keep
the existing TMEM216 sites available for TULP3 passage.

Replace the basal MKS1 pulse with equal dispersed input and
vary zone TMEM107. Compare B9 barrier assembly and GPR161 loss
at matched TMEM216 occupancy. Count MKS1 across dispersed,
basal, meckelin-associated and B9-associated forms once each.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_tmem216 import occupied
from runs.contributions.l12_b9d2 import mks
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MksRecruitment(Component):
    source = (
        "Assume stable prelocalized TMEM107 and 1/T recruitment at "
        "1 U each of TMEM107 and occupied Tectonic sites, matching "
        "B9 assembly at unit inputs. Pool recurrent local capture "
        "before B9 engagement. Neglect escape in this short pulse."
    )
    regulator: Stock = reads_amount(U)
    zone: Stock = reads_amount(U)
    dispersed: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    recruit = flow(source=dispersed, target=local, rate=on * regulator * zone * dispersed,
                   publish_total=True)


resident = cell.stock(cytosol, "zone_tmem107", U)
mobile = cell.stock(cytosol, "dispersed_mks1", U)
parts: tuple[Component, ...] = (
    MksRecruitment(regulator=resident, zone=occupied, dispersed=mobile, local=mks),
)
start: dict[Stock, Quantity] = {resident: 0 * U, mobile: 0 * U}

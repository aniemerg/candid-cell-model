"""R-HSA-3238691. Komekado et al., doi:10.1111/j.1365-2443.2007.01068.x
support two Wnt3a N-glycans and reduced secretion with glycan loss.
Follow the early-site-positive branch with a possible second miss.
Earlier misses remain unresolved ER clients during this pulse. Use
current PORCN substrate as the lipidation-competent pool, merging
glycoforms at that boundary. Do not infer direct WLS discrimination.

Replace a PORCN input with matched nascent WNT3A and vary competing
CDH1. Compare palmitoleoyl-CoA use and WLS capture. Each transfer
returns one dolichol carrier. First-site extent minus second-site
extent counts singly modified chains including delayed arrivals.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_cdh1_ost import CadherinWindow, active, donor, carrier
from runs.contributions.l03_porcn import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntWindow(CadherinWindow):
    source = (
        "Assume cotranslational STT3A access in ER with CDH1 window "
        "kinetics, translation prepaid. Select earlier Asn87 then "
        "Asn298. No site-specific human transfer constants assigned."
    )


class WntDelay(Component):
    source = (
        "Lump folding and glycan trimming before PORCN. Assume 1 T "
        "mean delay for dual occupancy and a fourfold delay for a "
        "single glycan to explore impaired maturation."
    )
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    fast = parameter(1 / T, nonnegative=True)
    slow = parameter(0.25 / T, nonnegative=True)
    complete = flow(source=double, target=ready, rate=fast * double, publish_total=True)
    delayed = flow(source=single, target=ready, rate=slow * single, publish_total=True)


chain, early, absent, late, second, single, double = states = tuple(
    cell.stock(cytosol, "er_wnt3a_" + name, U) for name in (
        "nascent", "osta_first", "early_miss", "late_window",
        "osta_second", "single_glycan", "dual_glycan",
    )
)
parts: tuple[Component, ...] = (
    WntWindow(chain=chain, enzyme=active, occupied=early, donor=donor, carrier=carrier,
              modified=late, missed=absent).named("wnt3a_first_window"),
    WntWindow(chain=late, enzyme=active, occupied=second, donor=donor, carrier=carrier,
              modified=double, missed=single).named("wnt3a_second_window"),
    WntDelay(single=single, double=double, ready=substrate),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

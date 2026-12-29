"""Q9UM22. PMID 30729188 human EPDR1 homodimer structure and
acidic liposome association with 5 mol% GM1 support membrane
contact. Test steric exclusion of GM2A and saposin B during residence.
No claim of direct extraction or catalytic activation. Count held
with GM1 backbones and terminal galactose, twice in EPDR1 chains.
Hepatocyte 35900 copies (PMID 35579278 row 10086) include other
pools and cannot assign the active lysosomal fraction.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_gm1 import lumen, lysosome
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EpdrContact(InhibitorBinding):
    source = (
        "Conditional acidic lumen only. Assume one membrane footprint "
        "per dimer masks one GM1 equivalent, independent of groove "
        "occupancy. Borrow GM2A association 1/(U T) and assume 2 T "
        "mean contact, twice the GLB1 saturation turnover time."
    )


free = cell.stock(lysosome, "epdr1_dimer", U)
held = cell.stock(lysosome, "epdr1_gm1_patch", U)
parts: tuple[Component, ...] = (
    EpdrContact(inhibitor=free, partner=lumen, bound=held),
    Access(pool=free).named("epdr1_dimer_access"),
    synthesis(free, 0 * U / T, source="Optional mature lysosomal dimer pulse."),
    degradation(free, 0.1 / T, source="Assume free lifetime five contact times."),
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}

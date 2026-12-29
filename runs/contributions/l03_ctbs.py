"""Q01459 360445–6 (IDA), PMID 16115860. The alpha1,6 mannosidase
requires the trimmed core. Assume reducing-end CTBS cleavage can follow
alpha1,3 removal on a free unfucosylated Man2GlcNAc2. Upstream release
from protein is outside this pulse. Feed both GlcNAc cuts to HEXB's
existing lumen pool and hence NAGK, with no additional export step.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_hexb import lumen
from runs.contributions.l09_mannose import core
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Chitobiase(Component):
    source = (
        "Assume permissive acidity and excess water. Borrow 1 U/T "
        "at unit inputs from MAN2B2 for matched dilute encounter rates."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(
        rate=activity * enzyme * intact,
        per_cycle=[spend(1, intact), form(1, trimmed), form(1, sugar)],
        publish_extent=True,
    )


active = cell.stock(lysosome, "mature_ctbs", U)
intact = cell.stock(lysosome, "alpha16_man2glcnac2", U)
cut = Chitobiase(enzyme=active, intact=intact, trimmed=core, sugar=lumen)
parts: tuple[Component, ...] = (
    cut,
    synthesis(active, 0.05 * U / T, source="Assume balanced delivery at unit CTBS."),
    degradation(active, 0.05 / T, source="Choose 20 T mean residence, slow vs core trimming."),
)
# At unit intact input remove CTBS and delivery to withhold the MAN2B2
# substrate. Twice intact + core + pair + released GlcNAc (including
# export and salvage) is constant for an isolated pulse.
start: dict[Stock, Quantity] = {active: 1 * U, intact: 0 * U}

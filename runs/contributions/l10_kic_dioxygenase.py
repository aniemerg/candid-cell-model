"""MAR06924. At fixed BCAT1 pulse compare BCKDH isovaleryl-CoA
supply with and without the hepatic side reaction. One C6 plus O2
yields C5 3-hydroxyisovalerate and CO2. No CoA activation assumed.
Retain free acid separately from mitochondrial 3-hydroxyisovaleryl-CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_hpd import active, hpp, oxygen, gas
from runs.contributions.l10_bcat1 import kic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KetoisocaproateCleavage(Component):
    source = (
        "PMID 11027593 human liver KIC dioxygenase activity 14.2% of "
        "total BCKDC. PMID 8814303 rat HPD has both activities. Borrow "
        "HPD assignment conditionally in humans instead of inferring a "
        "lipoxygenase. Set reference flux to 0.142 times l05_dbt unit "
        "input flux 0.5 U/T at 1 U enzyme, KIC and O2 without HPP. "
        "This ratio is a scale estimate, not a measured flux fraction. "
        "Assume low KIC occupancy, unit oxygen and HPP midpoints as in HPD."
    )
    enzyme: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.142 / (U * T), nonnegative=True)
    _sites = enzyme * (1 * U) / (1 * U + competitor)
    cleave = cycle(rate=activity * _sites * substrate * oxidant / (1 * U + oxidant),
                   per_cycle=[move(1, substrate, product), spend(1, oxidant), form(1, carbon)],
                   publish_extent=True)


acid = cell.stock(cytosol, "3_hydroxyisovalerate", U)
parts: tuple[Component, ...] = (
    KetoisocaproateCleavage(enzyme=active, competitor=hpp, substrate=kic,
                            oxidant=oxygen, product=acid, carbon=gas),
)
start: dict[Stock, Quantity] = {acid: 0 * U}

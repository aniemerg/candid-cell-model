"""R-HSA-5672817, Hosokawa et al. PMID 19211835, nutrient-dependent
association in mammalian cells. Reuse the cytosolic face of the
lysosome from l06_gator. Count one complex of each kind per pair.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_gator import active
from runs.contributions.l09_ulk import resting
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RaptorDocking(Component):
    source = (
        "Assume RAPTOR docking blocks AMPK access to resting ULK1 "
        "and the message-opening activity of occupied mTORC1 "
        "(substrate competition motivated by PMID 21460630). "
        "Borrow the 2/(U T) engagement and 0.5/T release scales "
        "of l06_gator message regulation."
    )
    surface: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=association * surface * substrate,
                 per_cycle=[spend(1, surface), spend(1, substrate), form(1, pair)])
    release = cycle(rate=dissociation * pair,
                    per_cycle=[spend(1, pair), form(1, surface), form(1, substrate)])


class NutrientInhibition(Component):
    source = (
        "R-HSA-5672010, Kim et al. PMID 21258367, mammalian glucose "
        "starvation and refeeding signaling. Use one inhibitory mark "
        "blocking AMPK engagement. Assume rapid product release, "
        "1 T transfer at unit ATP, and excess phosphatase removing "
        "the mark on the same 2 T scale as uncatalyzed dissociation."
    )
    pair: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=transfer * pair * atp,
                    per_cycle=[spend(1, pair), spend(1, atp), form(1, kinase),
                               form(1, inhibited), form(1, adp)])
    reset = cycle(rate=hydrolysis * inhibited,
                  per_cycle=[spend(1, inhibited), form(1, substrate), form(1, pi)])


inhibited = cell.stock(cytosol, "mtorc1_phosphorylated_ulk1_complex", U)
pair = cell.stock(cytosol, "surface_mtorc1_ulk1_complex", U)
parts: tuple[Component, ...] = (
    RaptorDocking(surface=active, substrate=resting, pair=pair),
    NutrientInhibition(pair=pair, kinase=active, inhibited=inhibited, substrate=resting,
                       atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=pair).named("mtorc1_ulk1_access"),
    Access(pool=active).named("surface_mtorc1_access"),
    Access(pool=resting).named("resting_ulk1_access"),
)
start: dict[Stock, Quantity] = {inhibited: 0 * U, pair: 0 * U}

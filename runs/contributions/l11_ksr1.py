"""Separate the MEK1 allosteric partner from the phosphorylation substrate.

Compare KSR1 pulses at equal BRAF and inactive MEK1. Bound MEK1 is
temporarily unavailable to competing RAF routes. Count it in the MEK
balance and track active MEK1 supply to l10_dusp7 and two ATP per event.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l10_dusp7 import mek1
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_pak5 import substrate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KSRRelay(Component):
    source = (
        "Q8IVT5, Nature doi:10.1038/nature25478. Mammalian KSR1-MEK "
        "allosterically activates BRAF to phosphorylate another MEK. "
        "Attribute catalysis to BRAF. Assume permissive localization, "
        "rapid BRAF engagement at 1 U half-response and KSR1 association "
        "at unit MEK matching 1/T dissociation. Bound scaffold protected "
        "from turnover. Borrow dual ATP event scale and inactive MEK "
        "allocation from l05_fgf19. Share free KSR1 above two pools/T."
    )
    scaffold: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    braf: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(scaffold, capacity=ceiling * scaffold, grant=proportional)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * scaffold * free,
                 per_cycle=[move(1, scaffold, bound), spend(1, free)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, scaffold), form(1, free)])
    activate = cycle(
        rate=activity * braf * bound / (1 * U + bound) * free * atp,
        per_cycle=[move(1, free, product), move(2, atp, adp)], publish_extent=True,
    )


ksr1 = cell.stock(cytosol, "available_ksr1", U)
bound = cell.stock(cytosol, "ksr1_mek1", U)
braf = cell.stock(cytosol, "ksr_responsive_braf", U)
relay = KSRRelay(scaffold=ksr1, bound=bound, braf=braf, free=substrate, product=mek1, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (relay, *(
    process for protein in (ksr1, braf) for process in (
        synthesis(protein, 0 * U / T, source="Optional pulse of competent partners."),
        degradation(protein, 0.05 / T, source="Assume 20 T lifetime as for MEK1."),
    )
))
start: dict[Stock, Quantity] = {ksr1: 0 * U, braf: 0 * U, bound: 0 * U}

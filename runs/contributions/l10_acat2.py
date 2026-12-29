"""Vary ACAT2 at matched AACS supply and free CoA. Cleavage returns
two acetyl-CoA to NAA80 and other cytosolic consumers. Each direction
preserves four carbons and two CoA groups. No matrix exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l07_aacs import acetoacetyl_coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CytosolicThiolase(Component):
    source = (
        "Q9BWD1 RHEA:21036. Human hepatic cytosolic thiolase "
        "PMID 7911016 supports C4 substrate without potassium activation. "
        "Borrow approximate cleavage equilibrium ratio 60000 from Lipid "
        "Metabolism, ISBN 9780323144278, p. 21 preview. Assume common "
        "volume, dilute encounter and 1/T cleavage at unit CoA and sites. "
        "Shared grants can shift accepted ratios away from requests."
    )
    sites: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(60000, within=(1, 1000000))
    condense = cycle(rate=activity * sites * acetyl * acetyl / ratio,
                     per_cycle=[spend(2, acetyl), form(1, keto), form(1, free)], publish_extent=True)
    split = cycle(rate=activity * sites * keto * free,
                  per_cycle=[spend(1, keto), spend(1, free), form(2, acetyl)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_acat2", U)
route = CytosolicThiolase(sites=active, acetyl=donor, keto=acetoacetyl_coa, free=coa)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at 1 U."),
    degradation(active, 0.05 / T, source="Assume persistence over 20 T relative to exchange."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

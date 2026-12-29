"""Compare YWHAB available for RNA-bound ZFP36L1 at matched active
AMPK and varying accessible KLC2. Each marked chain carries two ATP
phosphates and each occupied chain one YWHAB binding unit. No lysosome
direction or motor activation inferred from adaptor binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l04_brf1_ywhab import AdaptorProtection, ywhab
from runs.contributions.l10_alpha2 import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LightChainMarking(Component):
    source = (
        "PMID 21725060, biochemical AMPK phosphorylation at Ser545 "
        "and Ser582 promotes 14-3-3 binding. Use available alpha2-beta1-"
        "gamma3 as a conditional AMPK source, without isoform preference. "
        "Lump two transfers into one productive encounter with mean "
        "2 T at unit kinase and ATP as in l09_raptor. Assume active "
        "cohort sufficient without added AMP gain and no reset this pulse."
    )
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * enzyme * chain * atp,
                 per_cycle=[move(1, chain, marked), move(2, atp, adp)], publish_extent=True)


class KLC2Capture(AdaptorProtection):
    source = (
        "PMC3205853. Assume YWHAB represents the competent 14-3-3 "
        "cohort. Borrow l04_brf1_ywhab unit association and 2 T dwell."
    )


chain = cell.stock(cytosol, "accessible_klc2", U)
marked = cell.stock(cytosol, "klc2_ps545_ps582", U)
bound = cell.stock(cytosol, "ywhab_diphospho_klc2", U)
parts: tuple[Component, ...] = (
    LightChainMarking(enzyme=active, chain=chain, marked=marked, atp=atp_c, adp=adp_c),
    KLC2Capture(available=ywhab, substrate=marked, protected=bound),
)
start: dict[Stock, Quantity] = {chain: 0 * U, marked: 0 * U, bound: 0 * U}

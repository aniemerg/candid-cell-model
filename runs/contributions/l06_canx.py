"""Follow one sentinel glycan per ER pro-CDH1. Compare free calnexin
at equal translation input and track CK2 substrate and ER ADPGK sugar.
One terminal glucose returns per trimming event. Count free and bound CANX.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_mogs import glycosylated, diglucosylated
from runs.contributions.l06_cdh1_ck2 import bare
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_adpgk import glucose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CalnexinPass(Component):
    source = (
        "Reactome R-HSA-9932988 black box, Glc1Man9GlcNAc2-CDH1. "
        "doi:10.1016/S0014-5793(00)01665-3 ER lectin specificity. "
        "Resolve a single productive pass. Assume one CANX per client "
        "and release before glucosidase II trims the terminal glucose. "
        "Other luminal maturation implicit. Assume 1 T dwell and "
        "1/(U T) capture and trimming. No rejected fraction estimated."
    )
    free: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    diglucose: Stock = reads_amount(U)
    hydrolase: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    engage = cycle(rate=binding * free * client, per_cycle=[spend(1, free), move(1, client, bound)])
    depart = cycle(rate=release * bound, per_cycle=[form(1, free), move(1, bound, folded)])
    # Reactome R-HSA-9932352 and R-HSA-9932913. PMC3316936 synthetic
    # glycan studies support both cuts. Assume equal 1 U affinities,
    # sharing a single active site with 1/T limiting turnover.
    _available = activity * hydrolase * (1 * U) / (1 * U + diglucose + folded)
    expose = cycle(rate=_available * diglucose,
                   per_cycle=[move(1, diglucose, client), form(1, sugar)], publish_extent=True)
    trim = cycle(rate=_available * folded,
                 per_cycle=[move(1, folded, product), form(1, sugar)], publish_extent=True)


canx, mono, bound, folded, enzyme = (
    cell.stock(cytosol, "er_" + name, U) for name in (
        "free_canx", "glc1man9_cdh1", "canx_cdh1", "folded_glc1man9_cdh1", "active_ganab_prkcsh",
    )
)
parts: tuple[Component, ...] = (
    # One allocation across both cuts and all clients awaiting a free enzyme.
    Access(pool=enzyme).named("er_glucosidase_ii_access"),
    CalnexinPass(free=canx, client=mono, bound=bound, folded=folded,
                 diglucose=diglucosylated, hydrolase=enzyme, sugar=glucose, product=bare),
    synthesis(enzyme, 0.1 * U / T, source="Assume assembly maintaining 1 U glucosidase II."),
    degradation(enzyme, 0.1 / T, source="Borrow ADPGK illustrative 10 T residence."),
)
# Closed reusable lectin cohort during the pulse.
start: dict[Stock, Quantity] = {
    canx: 1 * U, mono: 0 * U, bound: 0 * U, folded: 0 * U, enzyme: 1 * U,
}

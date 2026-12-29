"""Compare ER donor entry at fixed GDP-mannose and NADPH input.
Entry draws down the GMDS feedback inhibitor. Count released GDP-fucose
across cytosol, lumen and modified sites. Each marked site releases one
luminal GDP. Keep other EMI sites and POFUT3 outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l06_gfus import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FoldedEmiFucose(Component):
    source = (
        "Q495W5 GO:0046922. doi:10.1038/s41589-024-01815-x human "
        "HEK293T EMI domain experiments support folded protein acceptors "
        "and ER localization. Follow one eligible site per folded domain. "
        "Assume effective net ER delivery 0.5/T under inward drive with "
        "counter-substrate buffered and transporter unresolved. Borrow "
        "GMDS branch transfer scale 1/(U^2 T) at low occupancy."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    delivery = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=delivery * outside, publish_total=True)
    transfer = cycle(rate=activity * enzyme * inside * site,
                     per_cycle=[move(1, inside, gdp), move(1, site, marked)],
                     publish_extent=True)


# Distinct ER lumen handles following l10_adpgk.
active, lumen, bare, marked, gdp = (
    cell.stock(cytosol, "er_" + name, U) for name in (
        "active_pofut4", "gdp_fucose", "folded_emi_site", "emi_o_fucose", "gdp",
    )
)
parts: tuple[Component, ...] = (
    FoldedEmiFucose(outside=donor, inside=lumen, enzyme=active, site=bare, marked=marked, gdp=gdp),
    synthesis(active, 0.05 * U / T, source="Assume delivery maintaining unit active enzyme."),
    degradation(active, 0.05 / T, source="Assume 20 T residence as in GMDS branch."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, lumen: 0 * U, bare: 0 * U, marked: 0 * U, gdp: 0 * U,
}

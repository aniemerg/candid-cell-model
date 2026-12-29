"""MAR01690 RHEA:54917. Compare 9-cis-retinoate and all-trans
retinoate formation by ALDH1A1 at matched input while varying NADP+.
Preserve one C20 isomer and NADP(H) across the reversible step.
Use a separate optional cis pulse without assuming isomerization.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_aldh1a1 import cis
from runs.contributions.l11_rdh11 import enzyme, route, nadp, nadph
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisRetinoidExchange(Component):
    source = (
        "Q8TC12 human RDH11 microsomal Vmax/Km ratio 9-cis vs trans "
        "retinal (1.6/0.19)/(18/0.5), nmol/min/mg and µM. Apply to "
        "l11_rdh11 dilute reduction. Borrow trans 50-fold reductive "
        "bias for cis at saturated cofactor (PMC3679379). Use cofactor "
        "Km ratio 0.8/0.23 µM (PMID 12036956), assuming competition, "
        "low total retinal load and buffered protons. Retain existing "
        "ER enzyme supply and turnover."
    )
    sites: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    bias = parameter(50, within=(0.001, 1000))
    _p = oxidized / ((0.8 / 0.23) * U)
    _h = reduced / (1 * U)
    _capacity = route.activity * ((1.6 / 0.19) / (18 / 0.5)) * sites / (1 + _p + _h)
    oxidize = cycle(rate=_capacity * alcohol * _p / bias,
                    per_cycle=[move(1, alcohol, aldehyde), move(1, oxidized, reduced)], publish_extent=True)
    reduce = cycle(rate=_capacity * aldehyde * _h,
                   per_cycle=[move(1, aldehyde, alcohol), move(1, reduced, oxidized)], publish_extent=True)


retinol = cell.stock(cytosol, "9_cis_retinol", U)
parts: tuple[Component, ...] = (
    CisRetinoidExchange(sites=enzyme, alcohol=retinol, aldehyde=cis, oxidized=nadp, reduced=nadph),
    Access(pool=cis).named("retinal_9_cis_access"),
)
start: dict[Stock, Quantity] = {retinol: 0 * U}

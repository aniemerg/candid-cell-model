"""MAR06671. Compare RDH5 delivery at matched free 11-cis-retinol
with and without AWAT2. Count a cis retinoid and C16 chain per
ester, returning one CoA. Do not transfer this ester to RPE65.
Assume joint access only in a supplied comparison cohort, without
inferring RPE and Müller cell mixing or routine coexpression.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_awat2 import enzyme
from runs.contributions.l11_rpe65 import alcohol
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisRetinolEsterification(Component):
    source = (
        "Q6E213 PMID 24799687 human MFAT comparison. Map 5.8 µM "
        "11-cis Km relative to 24.8 µM all-trans at 1 U all-trans "
        "midpoint. Scale l11_awat2 0.25/T by Vmax ratio 980/148 "
        "(pmol/min/mg) at 1 U acyl donor. Assume low all-trans load. "
        "GEM permits reverse CoA transfer, keep optional pending "
        "direct rate evidence. This is distinct from ester hydrolysis."
    )
    enzyme: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    activity = parameter((0.25 * 980 / 148) / (U * T), nonnegative=True)
    reverse = parameter(0 / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * acyl * cis / ((5.8 / 24.8) * U + cis),
                     per_cycle=[move(1, cis, ester), move(1, acyl, free)], publish_extent=True)
    return_acyl = cycle(rate=reverse * enzyme * free * ester,
                        per_cycle=[move(1, ester, cis), move(1, free, acyl)], publish_extent=True)


ester = cell.stock(cytosol, "er_11_cis_retinyl_palmitate", U)
route = CisRetinolEsterification(enzyme=enzyme, cis=alcohol, acyl=acyl_c, ester=ester, free=coa)
parts: tuple[Component, ...] = (route, Access(pool=alcohol).named("cis_retinol_access"))
start: dict[Stock, Quantity] = {ester: 0 * U}

"""Q14397. PMID 18809676 measured k_off = 0.013/s for the
hepatic GK:GKRP complex in the presence of F6P (SPR). Resolve
dissociation before pore transit, distinct from nuclear release.
Use the value only as a reference for the F6P-rich comparison.
Keep rapid sugar phosphate exchange and negligible sequestration
as in l08_gckr. No imposed GKRP mitochondrial activity.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l08_gckr import active, regulator, pair, f1p, f6p
from runs.contributions.l09_turnover import Access


class PreImportRelease(Component):
    source = (
        "Map 1 T locally to 60 s, giving 0.78/T dissociation at "
        "high F6P. Assume the same unit sugar midpoints as nuclear "
        "release and a twofold upper rate in F1P-rich conditions. "
        "The in vitro rate and 45 nM affinity do not calibrate "
        "the cytosol or the separate import step."
    )
    complexed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    six: Stock = reads_amount(U)
    off = parameter(0.78 / T, nonnegative=True)
    release = cycle(rate=off * complexed * (1 + (one + 0.5 * U) / (one + six + 1 * U)),
                    per_cycle=[spend(1, complexed), form(1, enzyme), form(1, regulator)],
                    publish_extent=True)


parts: tuple[Component, ...] = (
    PreImportRelease(complexed=pair, enzyme=active, regulator=regulator, one=f1p, six=f6p),
    Access(pool=pair).named("gckr_cytosolic_access"),
)
# Compare slow versus full pore transit after matched complex
# formation. Each dissociation restores one glucose-trapping GCK
# and one cytosolic regulator without an export or phosphate debit.
start: dict[Stock, Quantity] = {}

"""Human-GEM MAR04282 Q02252 RHEA:22993. Reuse ALDH6A1
for malonate semialdehyde from the UPB1 and ABAT route. Use
CO2 per GEM, with hydration available through matrix carbonic
anhydrase. Keep methylmalonate semialdehyde as a separate C4 pool.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_aldh6a1 import SemialdehydeAcylation, active, nad, nadh, coa
from runs.contributions.l03_pdk4 import acetyl_coa
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_idh3 import co2
from runs.contributions.l12_upb1 import aldehyde


class MalonateAcylation(SemialdehydeAcylation):
    source = (
        "Borrow methylmalonate reaction 0.4/(U³ T), assuming dilute "
        "alternative donors. Select oxidative decarboxylation with "
        "NAD+ reduction, retained enzyme and buffered protons."
    )


parts: tuple[Component, ...] = (
    MalonateAcylation(enzyme=active, aldehyde=aldehyde, oxidized=nad, reduced=nadh,
                      free=coa, acyl=acetyl_coa, carbon=co2),
    Access(pool=aldehyde).named("malonate_semialdehyde_access"),
)
# Each C3 diverted from ABAT return supplies C2 to citrate
# synthase and C1 to CA5A/B, drawing one CoA and one NAD+.
start: dict[Stock, Quantity] = {}

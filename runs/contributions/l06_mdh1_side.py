"""Human-GEM 2.2.0 MAR20206 (CC BY 4.0), RHEA:57174.
Compare shared oxoglutarate left for GOT1 with and without the
MDH1 side reaction at matched NADH. Preserve five carbons, oxidize
one NADH and add to the same S isomer as NaDC3. Do not deliver
to matrix L2HGDH without an explicit transport route.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_bbox1 import keto
from runs.contributions.l03_mdh2_side import MinorMDHReduction
from runs.contributions.l08_nadc3 import l2hg
from runs.contributions.l10_acly import mdh1, nad, nadh


class CytosolicMinorReduction(MinorMDHReduction):
    source = (
        "P40925, MAR20206. Select MDH1 under fixed buffered pH. "
        "Assume dilute activity 0.5e-7/(U² T), borrowing only the "
        "10^-7 relative efficiency from mitochondrial MDH (PMID "
        "17603759) and the cytosolic OAA coefficient from l10_acly. "
        "No measured MDH1 selectivity or oxygen dependence inferred."
    )


parts: tuple[Component, ...] = (
    CytosolicMinorReduction(enzyme=mdh1, keto=keto, acid=l2hg, donor=nadh, spent=nad),
)
start: dict[Stock, Quantity] = {}

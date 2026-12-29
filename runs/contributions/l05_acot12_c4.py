"""MAR20169 RHEA:40112. ECHDC1 returns the C4 ester after
ACC1 side carboxylation. Hydrolysis competes with that side reaction
and returns CoA to the same cytosolic pool. Compare MCT1 exchange
and carboxybiotin use at equal input. Count all butyryl groups in
ester, ethylmalonyl and free acid, including transported acid.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_acot12 import AcetylHydrolase, active, coa, atp_c, adp_c
from runs.contributions.l06_echdc1 import short
from runs.contributions.l08_mct1_pair import butyrate
from runs.contributions.l09_turnover import Access


class ButyrylRelease(AcetylHydrolase):
    source = (
        "Q8WYK0. Use Human-GEM short-chain assignment conditionally "
        "with cytosolic ester available. Assume 0.03/(U T) as for C6. "
        "Borrow ATP activation and ADP inhibition from human acetyl "
        "hydrolysis PMC4148856 in the dilute mixed substrate limit."
    )


parts: tuple[Component, ...] = (
    ButyrylRelease(enzyme=active, acetyl=short, free=coa, acetate=butyrate,
                   atp=atp_c, adp=adp_c, activity=0.03 / (U * T)),
    Access(pool=short).named("cytosolic_butyryl_access"),
)
start: dict[Stock, Quantity] = {}

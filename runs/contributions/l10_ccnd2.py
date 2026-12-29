"""P30279. Compare D1 delivery to UBTF and FOXM1c release at
fixed CDC37 output and increasing D2. P15 and D1 compete for free
CDK4. Each assembled pair retains one D2 and one kinase. Count
one ATP on activation and one per RB1 modified. No general E2F
release assumed for monophosphorylated RB1.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_cdk4_release import CyclinDActivation, cak, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cdk4 import Foxm1cRelease, factor, bound, marked, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CyclinDTwoActivation(CyclinDActivation):
    source = (
        "PMID 8343202 reconstituted D2-CDK4 RB kinase activity. "
        "Use the D1 route for import and CDK7 activation (PMID "
        "23622515), 1/T at unit partners. Assume activation faster "
        "than precursor pair loss and no D2-CDK6 in this cohort."
    )


class DTwoRelease(Foxm1cRelease):
    source = (
        "PMID 23333330 RB-dependent FOXM1c masking. Extend the "
        "l10_cdk4 responsive subset to D2 and assume equal transfer "
        "1/(U² T). Use the existing CTDSPL substrate pool."
    )


cyclin = cell.stock(cytosol, "free_cyclin_d2", U)
pair = cell.stock(nucleus, "cyclin_d2_cdk4_pre_activation", U)
active = cell.stock(nucleus, "active_cyclin_d2_cdk4", U)
parts: tuple[Component, ...] = (
    CyclinDTwoActivation(kinase=released, cyclin=cyclin, pair=pair, cak=cak,
                         ready=active, atp=atp_c, adp=adp_c),
    DTwoRelease(kinase=active, bound=bound, marked=marked, free=factor, atp=atp_c, adp=adp_c),
    Access(pool=bound).named("rb1_foxm1c_access"),
    Access(pool=cyclin).named("free_d2_access"),
    synthesis(cyclin, 0 * U / T, source="Conditional G1 pulse only."),
    degradation(cyclin, 0.1 / T, source="Assume 10 T free D2 lifetime."),
    degradation(active, 0.1 / T, source="Borrow D1-CDK4 lifetime, retire both partners."),
)
start: dict[Stock, Quantity] = {cyclin: 0 * U, pair: 0 * U, active: 0 * U}

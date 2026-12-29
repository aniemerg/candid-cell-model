"""Q16543. Select a productive CDK4 cohort after HSP90 release.
P11802 supports cyclin D1 association. PMID 23622515 identifies CDK7
as a human CDK4 activating kinase. Follow one forward Thr172 transfer
before the existing UBTF and RB1 reactions. Assume permissive assembly
factors and rapid nuclear entry. No direct activation by CDC37.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l02_cdc37 import released
from runs.contributions.l04_hhex import product
from runs.contributions.l05_ubtf import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class CyclinDActivation(Component):
    source = (
        "Assume one T pairing at unit cyclin and UBTF transfer scale "
        "for CDK7:cyclin H:MAT1. Activation persists over the pulse. "
        "l05_notch1 allocates free cyclin. l05_ubtf retires active pairs."
    )
    kinase: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cak: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    marking = parameter(1 / (U * U * T), nonnegative=True)
    import_pair = cycle(rate=binding * kinase * cyclin,
                        per_cycle=[move(1, kinase, pair), spend(1, cyclin)], publish_extent=True)
    activate = cycle(rate=marking * cak * pair * atp,
                     per_cycle=[move(1, pair, ready), move(1, atp, adp)], publish_extent=True)


pair = cell.stock(nucleus, "cyclin_d1_cdk4_pre_activation", U)
cak = cell.stock(nucleus, "active_free_cdk7_cyclin_h_mat1", U)
parts: tuple[Component, ...] = (
    CyclinDActivation(kinase=released, cyclin=product, pair=pair, cak=cak,
                      ready=active, atp=atp_c, adp=adp_c),
    synthesis(cak, 0.1 * U / T, source="Assume balanced delivery of 1 U non-TFIIH CAK."),
    degradation(cak, 0.1 / T, source="Borrow active CDK4 lifetime."),
)
# Vary ULK1 with matched CCND1 export. Compare UBTF readiness and
# NOTCH1 recruitment. Both pair states hold one kinase and one cyclin.
start: dict[Stock, Quantity] = {pair: 0 * U, cak: 1 * U}

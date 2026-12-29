"""P56945, PMID 19086031. Human glomerular mesangial cells:
ET-1 increases Pyk2-dependent Cas Y165/Y249 phosphorylation and
BCAR3 association. Select EDNRA for the pulse with p63RhoGEF absent.
Compare BCAR3 capture and SH2D3C recruitment at fixed PTPN12. Use
one representative phosphate as in the existing Cas reset route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ednra import bound, coupled
from runs.contributions.l02_cas import cas
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_ptpn12 import bare
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MesangialCas(Component):
    source = (
        "Approximate local PYK2 activity by competent abundance times "
        "ligand occupancy response with 1 U midpoint. Assume permissive "
        "calcium and Src. Pool kinase activation and any intermediary "
        "into net transfer at 1/(U² T), as for BCAR3-associated Src. "
        "ET-1 remains receptor-bound."
    )
    kinase: Stock = reads_amount(U)
    ligated: Stock = reads_amount(U)
    coupled: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    _signal = ligated + coupled
    mark = cycle(rate=activity * kinase * plain * donor * _signal / (1 * U + _signal),
                 per_cycle=[move(1, plain, modified), move(1, donor, spent)], publish_extent=True)


kinase = cell.stock(cytosol, "adhesion_competent_ptk2b", U)
parts: tuple[Component, ...] = (
    MesangialCas(kinase=kinase, ligated=bound, coupled=coupled, plain=bare,
                  modified=cas, donor=atp_c, spent=adp_c),
    Access(pool=bare).named("bare_bcar1_access"),
    synthesis(kinase, 0 * U / T, source="Optional mesangial PYK2 supply."),
    degradation(kinase, 0.1 / T, source="Match 10 T PTPN12 lifetime."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U}

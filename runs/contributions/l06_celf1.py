"""At equal cytosolic CELF1 input vary D3-CDK4 activity. Count one
ready eIF2 trimer per associated complex. Follow the remaining pool
available for l06_linear and l06_cp_loop rather than inferring splicing.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_exchange import ready
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CelfRecruitment(Component):
    source = (
        "OmniPath P11802-Q92879 and PMID 18570922. In a myogenic "
        "context model cytosolic cyclin D3-CDK4 separately from nuclear "
        "D1-CDK4. Count one CELF1 phosphorylation promoting eIF2 "
        "association. Use the limiting case of binding only after "
        "modification, one available trimer per complex, 1 T capture "
        "at unit inputs and 1 T residence. Assume 1/T transfer at "
        "unit kinase and ATP. Omit target-specific initiation and "
        "CELF1 turnover in this closed pulse. Hepatocyte half-lives "
        "from PMID 29449567 are not mapped to these cells or T."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    initiator: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    mark = cycle(rate=transfer * kinase * substrate * atp,
                 per_cycle=[move(1, substrate, modified), move(1, atp, adp)], publish_extent=True)
    bind = cycle(rate=association * modified * initiator,
                 per_cycle=[move(1, modified, associated), spend(1, initiator)])
    detach = cycle(rate=release * associated,
                   per_cycle=[move(1, associated, modified), form(1, initiator)])


active = cell.stock(cytosol, "active_cyclin_d3_cdk4", U)
free = cell.stock(cytosol, "celf1", U)
phospho = cell.stock(cytosol, "phospho_celf1", U)
bound = cell.stock(cytosol, "phospho_celf1_eif2", U)
route = CelfRecruitment(kinase=active, substrate=free, modified=phospho, initiator=ready,
                        associated=bound, atp=atp_c, adp=adp_c)
supply = synthesis(active, 0 * U / T, source="Conditional assembled complex pulse.")
loss = degradation(active, 0.1 / T, source="Borrow l05_ubtf 10 T kinase lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, free, phospho, bound)}

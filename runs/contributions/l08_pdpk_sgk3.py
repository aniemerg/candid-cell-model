"""OPM-Q15118-Q96BR1. Correct the ambiguous PDK1 label.
PMID 16790420 identifies endosome-associated Thr320 transfer by
phosphoinositide-dependent kinase PDPK1, distinct from the matrix
PDK1 of l03_pdk1. Use its SGK3 Ser486 numbering for the hydrophobic
motif. PMC5748840 supports mTORC2 dependence. PMC8318898 supports
PI3P-dependent activation. Use accessible INPP4A product here.

At equal SGK3 synthesis vary endosomal PI3P production and compare
NEDD4L phosphorylation and ENaC retrieval. Each fully marked SGK3
retains two phosphates. Count intermediates and retired protein,
and keep the independent l11_sgk3 pulse off for that comparison.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_ins_eif4b import pdpk, mtorc2
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_sgk3 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalSgk(Component):
    source = (
        "Assume mTORC2 first, unit dilute transfer at unit ATP and "
        "kinase, and 0.5 U lipid midpoint as in AKT2. Rapid PX domain "
        "access with negligible PI3P depletion. Retain active molecules "
        "at endosomes for a short pulse with no phosphatase reset."
    )
    lipid: Stock = reads_amount(U)
    mtor: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _local = transfer * donor * lipid / (0.5 * U + lipid)
    prime = cycle(rate=_local * mtor * resting,
                  per_cycle=[move(1, resting, primed), move(1, donor, spent)], publish_extent=True)
    activate = cycle(rate=_local * kinase * primed,
                     per_cycle=[move(1, primed, ready), move(1, donor, spent)], publish_extent=True)


resting = cell.stock(cytosol, "resting_sgk3", U)
primed = cell.stock(cytosol, "sgk3_pser486", U)
parts: tuple[Component, ...] = (
    EndosomalSgk(lipid=product, mtor=mtorc2, kinase=pdpk, resting=resting, primed=primed,
                 ready=active, donor=atp_c, spent=adp_c),
    synthesis(resting, 0 * U / T, source="Optional epithelial SGK3 delivery."),
    Access(pool=resting).named("resting_sgk3_access"),
    Access(pool=primed).named("primed_sgk3_access"),
    *(degradation(s, 0.1 / T, source="Match active SGK3 10 T life.") for s in (resting, primed)),
)
start: dict[Stock, Quantity] = {resting: 0 * U, primed: 0 * U}

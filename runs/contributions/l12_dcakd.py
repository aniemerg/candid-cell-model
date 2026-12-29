"""Conditional cytosol-facing dephospho-CoA phosphorylation.

R03 Q8WVC6 575164-5, GO:0004140 and RHEA:18245, 575170 outer membrane
(TAS). Row 575165 cites PMID 11923312, which describes the bifunctional
human PPAT/DPCK. It does not establish a rate for the distinct DCAKD
protein. NCBI Gene 79877 also lists predicted activity. Represent only
a candidate additional route. No attribution of baseline COASY output.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_naa80 import coa
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CandidateCoaKinase(Component):
    source = (
        "EC 2.7.1.24. Assume access to cytosolic substrates from the outer "
        "membrane and buffer protons. Model low occupancy with a synthetic "
        "turnover of 1/T at 1 U each ATP and dephospho-CoA. Return one ADP "
        "and make one CoA available in the same pool as NAA80 releases. "
        "Only the reaction extent isolates this source."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    catalytic = parameter(1 / (U * U * T), nonnegative=True)
    convert = cycle(
        rate=catalytic * enzyme * precursor * atp,
        per_cycle=[spend(1, precursor), spend(1, atp), form(1, product), form(1, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "candidate_active_dcakd", U)
precursor = cell.stock(cytosol, "dephospho_coa", U)
kinase = CandidateCoaKinase(enzyme=active, precursor=precursor, product=coa, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    kinase,
    synthesis(active, 0.025 * U / T, source="Assume maturation replaces loss at 0.25 U."),
    degradation(active, 0.1 / T, source="Illustrative active lifetime of 10 T."),
)
# Add only the precursor pulse of interest. The assumed active amount can
# be compared with catalytic = 0 without changing protein turnover.
start: dict[Stock, Quantity] = {active: 0.25 * U, precursor: 0 * U}

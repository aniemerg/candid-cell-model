"""Q96S52 PIGS. Free PIGS is the input to the PIGU and PIGS allotment
that completes a GPI transamidase chain set.

PMID 11483512 (Ohishi 2001, human and mouse mutant cells): PIG-S and
PIG-T sit in one complex with GAA1 and GPI8. Cells without PIG-S
still keep the other chains but cannot transfer GPI to protein, so
PIG-S is needed for activity and not for the stability of its
partners. Human structure doi:10.1038/s41594-022-00726-6 gives one
PIGS per complex.

l06_pigt joins the PIGK and PIGT pair with one PIGU and PIGS
allotment, which had a loss but no source. This file supplies that
allotment from free PIGS. So a finite PIGS supply now limits chain
sets, the assembled complex of l02_pigk through l05_gpaa1, anchor
attachment and exported GPI protein, while unused PIGK and PIGT
pairs wait and are lost at their own rates. At matched PIGK, PIGT
and GPAA1 vary PIGS input and compare those.

Measured (primary human hepatocyte total, median of three, PMID
35579278 EV2 Tab3 row 8356, all compartments): PIGS 117000 copies
per cell. With no matching estimate for PIGU or GPAA1 used here it
sets no ratio and does not set U.

Assumed: PIGU has no stock and is not limiting, so the 0.5/T
allotment step absorbs its encounter with PIGS. A complex without
PIGS is not represented as an inactive species. Since no chain set
forms without the allotment, the outcome for attachment is the same.
PIGS input is zero by default, like the other split inputs.
Illustrative, not a prediction. Implemented and parse-checked only.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l06_pigt import rest
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AllotmentFormation(Component):
    source = (
        "Structure stoichiometry, one PIGS with one PIGU per set. "
        "Assumed first-order in PIGS at 0.5/T with PIGU in excess "
        "and no release."
    )
    pigs: Stock = reads_amount(U)
    allotment: Stock = reads_amount(U)
    joining = parameter(0.5 / T, nonnegative=True)
    allot = flow(source=pigs, target=allotment, rate=joining * pigs, publish_total=True)


# Owned here: free ER PIGS. The allotment keeps its owner (l06_pigt), its
# policy and its loss.
pigs = cell.stock(cytosol, "er_available_pigs", U)
parts: tuple[Component, ...] = (
    AllotmentFormation(pigs=pigs, allotment=rest).named("l06_pigs_allotment_formation"),
    # Allotment and first-order loss both draw on free PIGS.
    Access(pool=pigs).named("l06_er_available_pigs_access"),
    synthesis(pigs, 0 * U / T, source="Optional ER insertion of PIGS for the split-input comparison."),
    degradation(pigs, 0.1 / T, source="Borrow the 10 T lifetime l06_pigt uses for free PIGT."),
)
start: dict[Stock, Quantity] = {pigs: 0 * U}

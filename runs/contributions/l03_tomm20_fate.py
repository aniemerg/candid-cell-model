"""UPM-Q15388. Marked TOMM20 that USP30 does not clear goes to the proteasome.

UniProt Q15388 PTM: TOMM20 is ubiquitinated by PRKN during mitophagy,
leading to its degradation, and deubiquitinated by USP30. PMID
24896179 (Bingol et al. 2014) and PMID 25621951 (Cunningham et al.
2015), human cells: USP30 removes Parkin-attached ubiquitin from
TOM20 and opposes its loss.

l09_tomm20 marks unpaired membrane TOMM20 through phosphorylated
Parkin and lets USP30 cleave the mark, but a marked receptor had no
other fate and waited for USP30 indefinitely. Here the marked
receptor is also taken by the shared proteasome of l09_turnover and
digested, returning its ubiquitin on capture as the RHOT2 route does.
USP30 protection and proteasomal loss now compete for the same
marked pool, which is the stability effect of deubiquitination.

Another component sees unpaired TOMM20 fall for good under sustained
Parkin activity. Through l03_samm50 docking and the receptor release
of l03_tomm20_exchange, entry sites then lose their receptor, so TOM
transit of every client declines unless USP30 keeps pace. Each
receptor is unpaired, docked, marked, USP30-held, proteasome-bound or
digested. Extraction from the membrane is implicit. Unpaired TOMM20
has no resolved supply in l03_samm50, so lost receptor is not
replaced in this closed cohort. Parkin is inactive at rest and the
default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rhot1 import ubiquitin
from runs.contributions.l09_tomm20 import tagged
from runs.contributions.l09_turnover import Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MarkedReceptorDelivery(Component):
    source = (
        "PMIDs 24896179 and 25621951, qualitative. No rate is taken "
        "from them. Borrow the l09_erad 0.5/(U T) proteasome encounter "
        "used for RHOT2, against the 1/(U T) USP30 capture of "
        "l09_tomm20. Assume rapid deubiquitination on capture. One "
        "ubiquitin stands for the chain."
    )
    marked: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    deliver = cycle(rate=capture * capacity * marked,
                    per_cycle=[move(1, marked, bound), spend(1, capacity), form(1, ub)],
                    publish_extent=True)


bound = cell.stock(cytosol, "proteasome_tomm20", U)
products = cell.stock(cytosol, "tomm20_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    MarkedReceptorDelivery(marked=tagged, capacity=free, bound=bound,
                           ub=ubiquitin).named("l03_deliver_marked_tomm20"),
    Process(bound=bound, free=free, products=products).named("l03_process_tomm20"),
)
# The marked pool keeps its policy in l09_tomm20. Illustrative: raise
# phosphorylated Parkin and compare entry sites and TomTransit extents
# across USP30 amounts.
start: dict[Stock, Quantity] = {bound: 0 * U, products: 0 * U}

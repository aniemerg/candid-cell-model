"""Q14145. PMID 24011591, cargo-associated p62 phosphorylation
increases KEAP1 affinity in an mTORC1-dependent process. Apply to
one accessible human Ser349 site per aggresome patch. Assume a
temporary pause before expansion until mark removal. Track NFE2L2
tagging versus aggregate clearance. Both new states retain one
aggregate and SQSTM1 cluster. Bound also holds one intact CRL3
assembly. No co-degradation inferred over the binding pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_gator import active
from runs.contributions.l09_keap1 import ligase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_aggresome import cluster
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CargoPriming(Component):
    source = (
        "Pool mTORC1-dependent transfer at 1 T for unit kinase and "
        "ATP. Assume permissive localization and excess phosphatase "
        "with 2 T mean reset for unoccupied patches only."
    )
    cargo: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    prime = cycle(rate=transfer * kinase * cargo * atp,
                  per_cycle=[move(1, cargo, marked), move(1, atp, adp)])
    clear = cycle(rate=reset * marked,
                  per_cycle=[move(1, marked, cargo), form(1, pi)])


class P62Retention(InhibitorBinding):
    source = (
        "Restrict competition to marked clusters. Borrow KEAP1 "
        "open-complex encounter 1/(U T) and release 0.5/T. "
        "Assume the retained dimer cannot capture NFE2L2."
    )


marked = cell.stock(cytosol, "aggresome_sqstm1_s349p", U)
held = cell.stock(cytosol, "aggresome_sqstm1_s349p_crl3_keap1", U)
parts: tuple[Component, ...] = (
    CargoPriming(cargo=cluster, marked=marked, kinase=active, atp=atp_c, adp=adp_c, pi=phosphate_c),
    P62Retention(inhibitor=marked, partner=ligase, bound=held),
    Access(pool=cluster).named("aggresome_sqstm1_access"),
    Access(pool=marked).named("aggresome_s349p_access"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}

"""PMID 11886857. Specific-site binding assay reports A3 Kd
276 ± 35 nM and A2 44 ± 7 nM for A2RE. Borrow the central ratio
only for an optional human oligodendrocyte precursor. Assume equal
on-rates and one available element per somatic MBP message. Test
competition for the A2-dependent CBF-A route. No A3-specific
transport law inferred. The prior somatic cohort has buffered A2.

At matched A2 and CBF-A vary A3 and follow distal ribosome demand.
Count one RNA in either binary complex or the loaded granule, then
in the shared distal pool. Hold A2 and CBF-A during transit and
return both on delivery. A3 returns intact on dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_hnrnpab as mbp
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class A2Delivery(Component):
    source = "Borrow 1 T unit CBF-A loading and 2 T delivery from the buffered cohort."
    ready: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    a2: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(0.5 / T, nonnegative=True)
    load = cycle(rate=capture * ready * factor,
                 per_cycle=[move(1, ready, loaded), spend(1, factor)])
    deliver = cycle(rate=travel * loaded,
                    per_cycle=[move(1, loaded, distal), form(1, a2), form(1, factor)], publish_extent=True)


rna, a2, a3, ready, alternate, loaded = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "mbp_exposed_a2re", "available_hnrnpa2", "available_hnrnpa3",
        "mbp_hnrnpa2", "mbp_hnrnpa3", "mbp_a2_cbfa_granule",
    )
)
parts: tuple[Component, ...] = (
    # Assume 1 T capture at 1 U, A2 residence 4 T. Scale A3 off-rate by Kd ratio.
    CapPartner(cap=rna, partner=a2, occupied=ready, association=1 / (U * T),
               dissociation=0.25 / T).named("mbp_a2_capture"),
    CapPartner(cap=rna, partner=a3, occupied=alternate, association=1 / (U * T),
               dissociation=(0.25 * 276 / 44) / T).named("mbp_a3_capture"),
    Access(pool=rna).named("mbp_a2re_access"),
    Access(pool=ready).named("mbp_a2_access"),
    Access(pool=mbp.free).named("mbp_cbfa_access"),
    A2Delivery(ready=ready, factor=mbp.free, loaded=loaded, a2=a2, distal=mbp.distal),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""Optional redistribution of existing Golgi SNARE capacity.

Q9NYM9 rows 723615, 723620 (Golgi localization and SNARE membership).
PMC9969905 supports GS15 on COG-dependent carriers. Assume one limiting
GS15/BET1L equivalent per ready or cis set in the two Golgi cohorts.
Assume local partner sets are in excess, allowing free BET1L to be
reassigned after NSF reset. No cargo specificity or exchange of intact
SNARE bundles is implied. The surface and autophagy routes stay distinct.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l08_ap5 as retrieval, l11_cog as stack


class Bet1lRedistribution(Component):
    source = (
        "Assume passive repartition after recycling. Use equal effective "
        "routing volumes because both illustrative reference cohorts have "
        "0.25 U ready. With exchange enabled, assume 2 T mean residence "
        "at either route, comparable to reuse after fusion."
    )
    golgi: Stock = reads_amount(U)
    retrieval: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    # l11_vps26b.GolgiAccess already allocates retrieval-ready sets.
    access = share(golgi, capacity=ceiling * golgi, grant=proportional)
    recruit = flow(source=golgi, target=retrieval, rate=exchange * golgi, publish_total=True)
    release = flow(source=retrieval, target=golgi, rate=exchange * retrieval, publish_total=True)


routing = Bet1lRedistribution(golgi=stack.ready, retrieval=retrieval.ready)
parts: tuple[Component, ...] = (routing,)
# No additional protein. Sum both ready and both cis pools to count
# total BET1L capacity. Setting exchange to zero isolates the two routes.
start: dict[Stock, Quantity] = {}

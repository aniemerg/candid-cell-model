"""R-HSA-9971054, PMID 29432121. Mammalian XRN2 accelerates
termination after CPSF73 cleavage. Supply a conditional ACTB
readthrough cohort already past the cut, distinct from released
FOS and PCF11 downstream fragments. The upstream RNA is outside
this pulse. For equal polymerase totals move the initial stalled
amount out of accessibility.free. Compare renewed promoter loading
and simultaneous XRN2 availability for FOS fragment processing.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.accessibility import free
from runs.contributions.l04_xrn2 import ProcessiveClearance, xrn2
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class PostCleavageRelease(Component):
    source = (
        "Assume one polymerase and accessible 5-prime monophosphate "
        "RNA per complex. Borrow 1 T XRN2 capture at unit inputs and "
        "2 T digestion. Assume rapid polymerase reset at encounter "
        "completion and slower independent release at 0.1/T. Follow "
        "released RNA separately. Buffered water and divalent metal."
    )
    polymerase: Stock = reads_amount(U)
    stalled: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    digested: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    pursue = cycle(rate=capture * enzyme * stalled,
                   per_cycle=[move(1, stalled, engaged), spend(1, enzyme)])
    terminate = cycle(rate=finish * engaged,
                      per_cycle=[move(1, engaged, digested), form(1, polymerase), form(1, enzyme)],
                      publish_extent=True)
    detach = cycle(rate=basal * stalled,
                   per_cycle=[move(1, stalled, released), form(1, polymerase)])


stalled, engaged, released, held, digested = states = tuple(
    cell.stock(nucleus, "actb_post_pas_" + label, U)
    for label in ("elongating_pol", "pol_xrn2", "detached", "detached_xrn2", "digested_rna")
)
parts: tuple[Component, ...] = (
    Access(pool=stalled).named("actb_post_pas_access"),
    PostCleavageRelease(polymerase=free, stalled=stalled, enzyme=xrn2, engaged=engaged,
                        released=released, digested=digested),
    ProcessiveClearance(free=xrn2, body=released, bound=held,
                        digested=digested).named("actb_post_pas_clearance"),
)
# Add stalled + engaged to Pol II, held + engaged to XRN2. All five count RNA bodies.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

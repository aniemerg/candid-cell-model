"""Q9H2J4. Protect a finite immature VEGFR2 cohort before ER exit.

PMIDs 23792958 and 26059764 support PDCL3 association with newly
synthesized VEGFR2 and reduced ubiquitylation. Select cytosolic
access to one ER membrane receptor unit as in l09_rnf121. Treat
RNF121 access as excluded during residence, without inferring a
direct interaction between ligase and chaperone. Leave unassisted
delivery intact. Count one coated receptor after PDCL3 release,
with processing and onward delivery included in Golgi transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cadm4 import surface
from runs.contributions.l09_rnf121 import precursor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ReceptorProtection(Component):
    source = (
        "Assume 1/(U T) encounter, 2 T escape and 1 T successful "
        "folding. No universal yield inferred. Only free PDCL3 "
        "turns over and release precedes coat recruitment."
    )
    helper: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    maturation = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * helper * receptor, per_cycle=[move(1, receptor, bound), spend(1, helper)])
    retry = cycle(rate=off * bound, per_cycle=[move(1, bound, receptor), form(1, helper)])
    release = cycle(rate=maturation * bound, per_cycle=[move(1, bound, ready), form(1, helper)],
                    publish_extent=True)


helper, bound, ready, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_pdcl3", "er_pdcl3_vegfr2", "er_exportable_vegfr2", "copii_vegfr2",
    "outbound_vegfr2", "golgi_vegfr2",
))
parts: tuple[Component, ...] = (
    Access(pool=helper).named("pdcl3_access"),
    Access(pool=bound).named("pdcl3_bound_access"),
    ReceptorProtection(helper=helper, receptor=precursor, bound=bound, ready=ready),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("kdr_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("kdr_arrival"),
    synthesis(helper, 0 * U / T, source="Optional mature endothelial chaperone pulse."),
    degradation(helper, 0.05 / T, source="Borrow free PDCL lifetime of 20 T."),
)
# Compare RNF121 commitment and VEGFA165 capture across PDCL3 pulses.
# Bound through Golgi each retain a receptor, only bound retains PDCL3.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

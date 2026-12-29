"""R-HSA-5617879. Human Q00056 and mouse somatic Hoxa4 protein
binding in PMID 7901228 support occupancy of its own locus.
Treat upstream binding opportunities as finite high and low affinity
classes, without inferring transcriptional feedback or copy numbers.
Assume rapid nuclear arrival from the optional developmental pulse.

At equal HOXA4 input vary other shared ribosome demand (e.g. HOXA3)
for high-affinity occupancy. Include both bound forms in protein totals
and one site in each cognate complex. Only free protein turns over.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxa4_message", "hoxa4_inactive", "hoxa4_ribosomes")
)
free, high, low, strong, weak = (
    cell.stock(nucleus, name, U) for name in (
        "available_hoxa4", "hoxa4_high_sites", "hoxa4_low_sites", "hoxa4_high_bound", "hoxa4_low_bound",
    )
)
parts: tuple[Component, ...] = (
    # Borrow generic processing, 4 T template life, 1/(U T) loading and 1/T completion.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxa4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_hoxa4"),
    degradation(free, 0.05 / T, source="Borrow 20 T HOXA1 lifetime."),
    Access(pool=free).named("hoxa4_access"),
    # Assume equal 1/(U T) association and twofold residence contrast
    # around the illustrative nuclear partner scale. No measured ratios.
    CapPartner(cap=high, partner=free, occupied=strong, association=1 / (U * T),
               dissociation=0.5 / T).named("hoxa4_strong"),
    CapPartner(cap=low, partner=free, occupied=weak, association=1 / (U * T),
               dissociation=1 / T).named("hoxa4_weak"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, engaged, free, high, low, strong, weak)}

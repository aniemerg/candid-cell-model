"""Q13425 with P46939. PMID 11483505, insulinoma cells: the
granule protein ICA512 binds the beta2-syntrophin PDZ domain, and
beta2-syntrophin binds utrophin and so cortical actin. Stimulation
of secretion dephosphorylates beta2-syntrophin and brings calcium
and calpain-dependent cleavage of the ICA512 tail, which frees the
granule. PMIDs 10725395 and 11043403 are not used for rates.

Dock beta2-syntrophin on actin-bound utrophin spans of
l01_utrophin and let the anchor hold cortical insulin granules of
l01_ins_granule. A held granule cannot fuse. Calcium releases it.
More anchors therefore lower basal release and leave a pool that
calcium mobilizes. The utrophin span is the one beta-dystrobrevin
and TAPP2 use, so those contacts and the masked ACTB respond too.

ICA512 is not a stock. Each cortical granule is taken to carry
one accessible tail, and a released granule may tether again, so
permanent loss of cleaved tails is not tracked. Off without
beta2-syntrophin supply. At fixed granules and SNARE sets vary
beta2-syntrophin or utrophin and compare insulin release at low
and high calcium. Anchor counts one UTRN, fourteen ACTB and one
SNTB2. Held adds one granule. PMID 35579278 EV2 Table 3 totals
(SNTB2 5.5e4 row 5449, UTRN 7.73e4 row 4373) and PMID 29449567
half-lives (SNTB2 60.5 and 58.3 h) are not mapped to U or T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_ins_granule import cortical
from runs.contributions.l01_utrophin import spans
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GranuleRestraint(Component):
    source = (
        "PMID 11483505 gives the chain of contacts and the "
        "stimulus-dependent release, no rate constants. Assumed: "
        "one syntrophin per utrophin span and one granule per "
        "anchor, 1/(U T) encounters, 0.1/T anchor release as for "
        "syntrophin on dystrobrevin, 0.1/T basal granule escape "
        "and up to 1/T release with a 1 U calcium midpoint. "
        "Syntrophin dephosphorylation and calpain are lumped into "
        "the calcium term. Calcium is read and not consumed."
    )
    span: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    granule: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.1 / T, nonnegative=True)
    escape = parameter(0.1 / T, nonnegative=True)
    cleavage = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    dock = cycle(rate=capture * span * adaptor,
                 per_cycle=[move(1, span, anchor), spend(1, adaptor)])
    undock = cycle(rate=off * anchor, per_cycle=[move(1, anchor, span), form(1, adaptor)])
    tether = cycle(rate=capture * anchor * granule,
                   per_cycle=[move(1, anchor, held), spend(1, granule)])
    slip = cycle(rate=escape * held, per_cycle=[move(1, held, anchor), form(1, granule)])
    free = cycle(rate=cleavage * held * ca / (half + ca),
                 per_cycle=[move(1, held, anchor), form(1, granule)], publish_extent=True)


adaptor, anchor, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "cortical_sntb2", "utrn_actb14_sntb2", "utrn_actb14_sntb2_insulin_granule",
))
parts: tuple[Component, ...] = (
    GranuleRestraint(span=spans, adaptor=adaptor, anchor=anchor, granule=cortical,
                     held=held, ca=calcium).named("l01_sntb2_utrn_granule_restraint"),
    *(Access(pool=s).named(label) for s, label in (
        (adaptor, "l01_cortical_sntb2_access"), (anchor, "l01_utrn_sntb2_anchor_access"),
        (held, "l01_utrn_sntb2_granule_access"))),
    synthesis(adaptor, 0 * U / T, source="Optional beta-cell SNTB2 supply. No Translation makes it."),
    degradation(adaptor, 0.05 / T, source="Assume a 20 T free lifetime. Anchored forms protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

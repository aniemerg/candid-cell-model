"""O95758. Nucleic Acids Res 43:5586 (2015), human cell data.
PTBP1 represses PTBP3 exon 2. Model an optional exon 4 positive
cohort. Pool translation starting downstream on skipped templates
into one shortened product. Assume the same effective protein yield
rate as full-length, omitting unsuccessful starts and position effects.
Compare PTBP1 left for FGFR2 and the short fraction of newly made
PTBP3 at matched incoming RNA. Count PTBP1 also in bound messages,
and one RNA in each free, committed, exported or TAP-held state.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l04_srrm4 as route, translation as tr
from runs.contributions.l04_fgfr2_ptb import ptb
from runs.contributions.l04_nsrp1 import V5Commitment
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Ptbp3Inclusion(Component):
    precursor: Stock = reads_amount(U)
    source = "Borrow CD44 1 T capture at unit PTBP1 and 1 T processing. Match basal inclusion."
    included: Stock = reads_amount(U)
    basal = parameter(1 / T, nonnegative=True)
    retain = flow(source=precursor, target=included, rate=basal * precursor)


pre, held, included, skipped = (
    cell.stock(nucleus, "ptbp3_" + name, U) for name in ("precursor", "ptbp1_bound", "ex2", "skip2")
)
parts: tuple[Component, ...] = (
    Access(pool=pre).named("ptbp3_pre_access"),
    Ptbp3Inclusion(precursor=pre, included=included),
    V5Commitment(precursor=pre, factor=ptb, occupied=held, product=skipped).named("ptbp3_exclusion"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pre, held, included, skipped)}
for name, nuclear in (("ptbp3_long", included), ("ptbp3_short", skipped)):
    loaded = cell.stock(nucleus, name + "_tap", U)
    message, inactive, busy, product = (
        cell.stock(cytosol, name + suffix, U) for suffix in ("_message", "_inactive", "_ribosomes", "_product")
    )
    parts += (
        route.export.HostDelivery(nuclear=nuclear, receptor=route.export.tap.pair,
                                  loaded=loaded, message=message).named(name + "_export"),
        tr.MessageDecay(message=message, inactive=inactive).named(name + "_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy, product=product).named(name + "_translation"),
    )
    start.update({s: 0 * U for s in (loaded, message, inactive, busy, product)})

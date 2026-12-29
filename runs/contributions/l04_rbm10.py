"""P98175, PMID 28586478. Human cell data support RBM10
autorepression by skipping exons 6 or 12 with subsequent NMD.
Resolve exon 6 only, holding other choices productive. Include
one nuclear factor on committed RNA until splice completion and
return new protein rapidly to the nucleus. Treat the alternative
MINAS-60 reading frame separately as in l06_minas60.

At fixed precursor vary initial factor. Follow NXF1 use, arrival
at UPF3B selection and subsequent full-length translation. Count
RNA once through either export route, including TAP occupancy.
Rapid first termination inferred for the skipped cohort. Borrow
PTBP3 unit-factor and basal 1 T delays and RBM39 export kinetics.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l04_ptbp3 import Ptbp3Inclusion, V5Commitment
from runs.contributions.l04_rbm39 import export, surveillance, tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


pre, free, held, full, skipped, intact, short = nuclear = tuple(
    cell.stock(nucleus, "rbm10_" + key, U)
    for key in ("precursor", "free", "committed", "full", "skip6", "tap_full", "tap_skip6")
)
message, busy, inactive = (cell.stock(cytosol, "rbm10_" + key, U)
                           for key in ("message", "ribosomes", "inactive"))
parts: tuple[Component, ...] = (
    Access(pool=pre).named("rbm10_choice"),
    Access(pool=free).named("rbm10_access"),
    Ptbp3Inclusion(precursor=pre, included=full).named("rbm10_retention"),
    V5Commitment(precursor=pre, factor=free, occupied=held, product=skipped).named("rbm10_skip6"),
    export.HostDelivery(nuclear=full, receptor=export.tap.pair, loaded=intact,
                        message=message).named("rbm10_full_export"),
    export.HostDelivery(nuclear=skipped, receptor=export.tap.pair, loaded=short,
                        message=surveillance.message).named("rbm10_skip_export"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=free).named("rbm10_translation"),
    tr.MessageDecay(message=message, inactive=inactive).named("rbm10_decay"),
    degradation(free, 0.1 / T, source="Borrow RBM39 free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*nuclear, message, busy, inactive)}

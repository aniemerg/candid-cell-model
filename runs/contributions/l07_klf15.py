"""A hepatic clock pulse reaches matrix OTC through KLF15 expression.

R-HSA-8878702 and PMC3299986. Borrow mouse liver BMAL1 and KLF15
promoter occupancy, Klf15 reporter activation and direction of OTC
activity. Collapse four clock response elements into one effective
KLF15 footprint. Select competent S90-BMAL1:T451,T461-CLOCK. No
cardiac context or direct human quantitative transfer assumed.

Allocate 0.001 U each of KLF15 and OTC responsive sites from residual
Pol II weight. Vary KLF15 sites at equal CLOCK, carbamoyl phosphate
and ornithine. Follow KLF15 translation, OTC delivery and matrix
citrulline production. Count one factor per occupied footprint.
Rapid nuclear import follows translation. OTC translation, assembly
and matrix import remain in its original effective supply, retaining
basal expression outside the induced message pool.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l03_cps1 as liver, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_clock import clock_bmal1
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_sirt1_expression import SirtSupply
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class KlfSite(PromoterBinding):
    source = "PMC3299986. Assume 1/(U T) accessible binding and 2 T residence at each locus."


class KlfOutput(MNTTemplate):
    source = "PMC3299986. Assume one rapidly exported RNA per weighted Pol II completion."


class OtcSupply(SirtSupply):
    source = "Assume twofold ceiling and 0.001 U induced message midpoint as for NOCT."


vacant, bound, factor, target, occupied = (
    cell.stock(nucleus, key, U) for key in (
        "klf15_site", "klf15_clock_bmal1", "free_klf15", "otc_site", "otc_klf15",
    )
)
message, inactive, engaged, induced, retired = (
    cell.stock(cytosol, key, U) for key in (
        "klf15_mrna", "klf15_inactive_mrna", "klf15_ribosomes", "otc_induced_mrna", "otc_retired_mrna",
    )
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, factor, target, occupied, message, inactive, engaged, induced, retired)
}
supply, = (p for p in liver.parts if isinstance(p, pt.Synthesis) and p.protein.key == liver.otc.key)
parts: tuple[Component, ...] = (
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=factor).named("translate_klf15"),
    RemodelerAccess(pool=factor).named("klf15_access"),
    pt.degradation(factor, 0.1 / T, source="Borrow hepatic TCF19 10 T mean free lifetime."),
    OtcSupply(supply=supply.produce, message=induced),
)
for label, regulator, site, held, rna, lost in (
    ("klf15", clock_bmal1, vacant, bound, message, inactive),
    ("otc", factor, target, occupied, induced, retired),
):
    parts += (
        KlfSite(free=regulator, vacant=site, bound=held, opened=ac.opened, closed=ac.closed)
        .named(label + "_promoter_binding"),
        KlfOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=held, message=rna).named(label + "_induced_output"),
        tr.MessageDecay(message=rna, inactive=lost).named(label + "_induced_decay"),
    )

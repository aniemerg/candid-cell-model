"""Q6ZVD7 isoform A. PMID 22253775, human SH-SY5Y cells,
supports occupancy of the CCNB1 promoter and increased expression.
Select a permissive G2 pulse with nuclear STOX1A, distinct from
the maternal message. Hold cell cycle state fixed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_fzr1 import cyclin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CyclinPromoter(Component):
    source = (
        "One effective STOX1A binding unit per available promoter. "
        "Assume 1 T occupancy and one message per T while bound as "
        "in l03_atp5b_promoter. Buffer Pol II and maturation with "
        "one T export delay. Conserve factor during a short pulse."
    )
    factor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    recruit = cycle(rate=capture * site * factor,
                    per_cycle=[move(1, site, bound), spend(1, factor)])
    release = cycle(rate=turnover * bound,
                    per_cycle=[move(1, bound, site), form(1, factor)])
    transcribe = flow(source=external("implicit_nucleotides"), target=transcript,
                      rate=turnover * bound, publish_total=True)
    export = flow(source=transcript, target=message, rate=turnover * transcript, publish_total=True)


factor, site, bound, transcript = (
    cell.stock(nucleus, name, U) for name in (
        "nuclear_stox1a", "ccnb1_open_site", "ccnb1_stox1a", "ccnb1_before_export",
    )
)
message, inactive, engaged = (
    cell.stock(cytosol, "somatic_ccnb1_" + name, U) for name in ("mrna", "inactive", "ribosomes")
)
parts: tuple[Component, ...] = (
    CyclinPromoter(factor=factor, site=site, bound=bound, transcript=transcript, message=message),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=cyclin).named("translate_g2_ccnb1"),
    tr.MessageDecay(message=message, inactive=inactive).named("g2_ccnb1_decay"),
)
# At fixed CDK1 compare IRP2 phosphorylation and RFPL1 turnover
# across STOX1A inputs. Each transcript is nuclear, exported or
# retired. Bound plus free factor stays fixed during reuse.
start: dict[Stock, Quantity] = {
    factor: 0 * U, site: 1 * U, bound: 0 * U, transcript: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}

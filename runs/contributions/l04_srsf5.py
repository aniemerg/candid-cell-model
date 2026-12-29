"""PMID 15684423. SRp40 Ser86 phosphorylation in vitro and
Akt2-dependent PKC beta-II expression in mouse fibroblasts and
muscle. Borrow direction for a conditional human insulin-responsive
muscle precursor. Do not fit the 54% tissue difference or infer
that all beta-I transcripts shift. Resolve only an alternative
cohort using the beta-II exon or bypassing it for beta-I.

Assume rapid access of shuttling SRSF5 to active cytosolic AKT2
and return of phosphorylated factor to nucleus. No reset within
the observation interval. At matched precursor and SRSF5 vary AKT2
for TAP demand and beta-II delivery. Count one ATP-derived phosphate
on each marked or RNA-bound factor. One RNA through either outcome.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l04_srrm4 as splice, l11_c2cd5 as signal, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs.expression_inventory import cytosol


class Srp40Mark(Component):
    source = "Assume 1 T transfer at unit kinase and ATP, matching AKT2 activation."
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)


class BetaChoice(splice.NeuralChoice):
    source = "Borrow 1 T capture at unit phosphorylated factor and 1 T resolution from PTBP2."


plain = cell.stock(cytosol, "shuttling_srsf5", U)
marked, precursor, bound, a, b, first, second = nuclear = tuple(
    cell.stock(nucleus, key, U) for key in (
        "srsf5_ps86", "prkcb_precursor", "prkcb_srsf5", "prkcb_beta_i", "prkcb_beta_ii",
        "tap_prkcb_beta_i", "tap_prkcb_beta_ii",
    )
)
short = cell.stock(cytosol, "prkcb_beta_i_message", U)
long = cell.stock(cytosol, "prkcb_beta_ii_message", U)
parts: tuple[Component, ...] = (
    Srp40Mark(kinase=signal.akt2, plain=plain, marked=marked, atp=energy.atp_c, adp=energy.adp_c),
    splice.Access(pool=precursor).named("prkcb_choice_access"),
    BetaChoice(precursor=precursor, factor=marked, bound=bound, included=b, skipped=a),
    splice.export.HostDelivery(nuclear=a, receptor=splice.export.tap.pair,
                               loaded=first, message=short).named("prkcb_i_export"),
    splice.export.HostDelivery(nuclear=b, receptor=splice.export.tap.pair,
                               loaded=second, message=long).named("prkcb_ii_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (plain, *nuclear, short, long)}

"""Separate ribosome maturation from disposal of its excised spacer.

Q8N3Z6 nucleolar IDA 539846 and GO:0071035. Human TRAMP-like factor
experiments (PMID 27434818) support PAPD5–ZCCHC7 association in the
presence of RRP6 and turnover of 5' ETS fragments. Assign one pooled
spacer fragment to each A1 cleavage. Count this coproduct using the
same sole pre-A1 exit, leaving intact rRNA on its established path.
The data do not warrant a competing sink for intact 47S.

Represent the first adenylate addition as a minimal one-ATP debit,
followed by recovery of that adenylate as AMP. Additional tailing and
helicase work remain unresolved. Use rapidly exchanging cytosolic
nucleotides. Pool RRP6 activity with associated exosome machinery.
Assume nonlimiting RRP6 for recruitment but retain explicit dependence
on RRP6 for clearance. Unit enzyme, adaptor and donor give 1/T hazards
comparable to A1 cleavage, with tenfold slower enzyme renewal.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, external, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_dtd1 as products, l05_processome as ss, l10_exchange as energy
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SpacerTurnover(Component):
    source = "PMID 27434818. ZCCHC7 is an adaptor in the modeled tailing route."
    pre: Stock = reads_amount(U)
    spacer: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    tagging = parameter(1 / (U * U * U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    excised = flow(
        source=external("implicit_pre_rrna_spacers"), target=spacer,
        rate=ss.processing.cleavage * pre, publish_total=True,
    )
    tail = cycle(
        rate=tagging * adaptor * writer * spacer * atp,
        per_cycle=[spend(1, spacer), spend(1, atp), form(1, tagged), form(1, ppi)],
        publish_extent=True,
    )
    digest = cycle(
        rate=turnover * nuclease * tagged,
        per_cycle=[spend(1, tagged), form(1, cleared), form(1, amp)], publish_extent=True,
    )


adaptor = cell.stock(nucleus, "available_zcchc7", U)
papd5 = cell.stock(nucleus, "active_papd5", U)
rrp6 = cell.stock(nucleus, "active_rrp6_exosome", U)
spacer = cell.stock(nucleus, "excised_5ets", U)
tagged = cell.stock(nucleus, "adenylated_5ets", U)
cleared = cell.stock(nucleus, "digested_5ets_equivalents", U)
processing = SpacerTurnover(
    pre=ss.pre, spacer=spacer, tagged=tagged, cleared=cleared, adaptor=adaptor, writer=papd5,
    nuclease=rrp6, atp=energy.atp_c, amp=products.amp, ppi=products.ppi,
)
parts: tuple[Component, ...] = (
    processing,
    *(rule for enzyme in (papd5, rrp6) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced nucleolar arrival."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T lifetime."),
    )),
)
# Stable adaptor cohort. Track only newly excised material.
start: dict[Stock, Quantity] = {
    adaptor: 1 * U, papd5: 1 * U, rrp6: 1 * U, spacer: 0 * U, tagged: 0 * U, cleared: 0 * U,
}

"""Conditional adrenal signal at an existing SF-1 promoter.

Mouse Y1 adrenocortical cells (PMID 22199361) link cAMP-activated
HIPK3 to Daxx Ser669 phosphorylation and JNK/c-Jun-dependent Cyp11a1
activation. Borrow direction for human DAXX without assigning a human
site number. Represent the downstream cascade as a saturable increase
in productive output on the existing SF-1:TRERF1:p300 cohort. The
effect requires both a supplied kinase signal and receptive promoter.
Assume signaling DAXX temporarily unavailable for SPOP and H3.3 binding.
No production of additional DAXX. Assume rapid nucleotide exchange.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, parameter, reads_amount, reads_flow, spend
from runs.contributions import l07_daxx as partner, l07_trerf1 as promoter
from runs.contributions import l10_exchange as energy, l10_nak as ions
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class AdrenalSignal(Component):
    source = (
        "Q9H422. Assume 1 T phosphorylation at unit kinase and ATP, "
        "2 T until phosphatase reset as for coactivator dissociation. "
        "Assume half of a 50% maximal enhancement at 1 U phospho-DAXX."
    )
    kinase: Stock = reads_amount(U)
    daxx: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    output: Flow = reads_flow(U / T)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    gain = parameter(0.5, nonnegative=True)
    phosphorylate = cycle(
        rate=activity * kinase * daxx * atp,
        per_cycle=[spend(1, daxx), spend(1, atp), form(1, signal), form(1, adp)],
        publish_extent=True,
    )
    restore = cycle(rate=reset * signal,
                    per_cycle=[spend(1, signal), form(1, daxx), form(1, phosphate)])
    stimulate = control(target=output, replace=output.baseline * (1 + gain * signal / (signal + 1 * U)))


active = cell.stock(nucleus, "active_hipk3", U)
signal = cell.stock(nucleus, "hipk3_phospho_daxx", U)
parts: tuple[Component, ...] = (
    AdrenalSignal(kinase=active, daxx=partner.daxx, signal=signal, atp=energy.atp_c,
                  adp=energy.adp_c, phosphate=ions.phosphate_c, output=promoter.output.transcribe),
    synthesis(active, 0 * U / T, source="Supply activated kinase only in an adrenal pulse."),
    degradation(active, 0.1 / T, source="Assume active nuclear lifetime 10 T as for PRP4K."),
)
start: dict[Stock, Quantity] = {active: 0 * U, signal: 0 * U}

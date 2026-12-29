"""Munc13-2 at the terminal speeds Munc18-1 templating of the SNARE bundle.

At matched terminal Munc18-1, syntaxin-1, VAMP2 and SNAP25 vary
UNC13B. Compare templates, assembled SNARE bundles and the calcium and
SYT1 gated release of glutamate that reads them, and syntaxin-1 and
VAMP2 left for tomosyn, amisyn and synuclein. UNC13B is a retained
catalyst. Each event puts one Munc18-1, syntaxin-1 and VAMP2 into the
existing template. Silent without UNC13B, which starts empty.
Implemented without execution. No behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l11_stx1a import sm, template
from runs.contributions.l11_zdhhc17 import syntaxin, terminal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PrimingCatalysis(Component):
    source = (
        "R-HSA-210426 with UNC13B O14795 as participant and regulator. "
        "PMID 10440375 (measured, Munc13-1 knockout mouse hippocampal "
        "neurons): glutamatergic vesicles dock but do not become "
        "fusion competent, with release absent to action potentials, "
        "calcium ionophore or hypertonic sucrose, while GABAergic "
        "synapses are unaffected. Transfer the priming role to the "
        "Munc13-2 paralog of the event, assumed. PMID 17989281 "
        "Munc18-1 binds closed syntaxin-1 and the assembling SNARE "
        "complex. l11_stx1a lumps Munc13-assisted opening into its "
        "1/(U² T) templating, which stays as a permissive baseline. "
        "Add the resolved increment here, linear in UNC13B and equal "
        "to that baseline at 1 U, assumed. The shared SNARE pool "
        "cannot make the requirement specific to glutamatergic "
        "vesicles, so every transmitter that reads the bundle "
        "responds. Diacylglycerol and calcium activation of UNC13B, "
        "RIM and RAB3A docking and the complexin clamp are not "
        "resolved. Sharing of Munc18-1, syntaxin-1 and VAMP2 stays "
        "with l11_stx1a, l01_stxbp6 and l01_syn1_anchor."
    )
    catalyst: Stock = reads_amount(U)
    sm: Stock = reads_amount(U)
    stx: Stock = reads_amount(U)
    vamp: Stock = reads_amount(U)
    template: Stock = reads_amount(U)
    opening = parameter(1 / (U * U * U * T), nonnegative=True)
    prime = cycle(rate=opening * catalyst * sm * stx * vamp,
                  per_cycle=[move(1, sm, template), spend(1, stx), spend(1, vamp)],
                  publish_extent=True)


unc13b = cell.stock(cytosol, "terminal_unc13b", U)
parts: tuple[Component, ...] = (
    PrimingCatalysis(catalyst=unc13b, sm=sm, stx=syntaxin, vamp=terminal,
                     template=template).named("l11_unc13b_priming"),
    synthesis(unc13b, 0 * U / T, source="Optional neuronal terminal supply."),
    degradation(unc13b, 0.05 / T, source="Assume the 20 T free lifetime of terminal Munc18-1."),
)
start: dict[Stock, Quantity] = {unc13b: 0 * U}

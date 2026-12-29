"""Active PKA marks basal GLI2:SUFU and withholds it from ciliary activation.

Reactome R-HSA-5610717 (release 99, Reaction, ciliary base, inferred
from mouse): GLI2:SUFU + 4 ATP -> p4S-GLI2:SUFU + 4 ADP, catalysed by
the PKA catalytic subunit set. PMIDs 16611981, 17283082 and 19056373
(mouse cells and knock-in embryos) show that four C-terminal PKA
sites are required for GLI2 degradation and limited processing, and
that the marks prime CK1 and GSK3 sites read by beta-TrCP. No rate
constant is reported, so the coefficient is assumed.

Reuse the basal GLI2:SUFU complex of l01_gli2_ift, which assumed
permissive PKA, and the cAMP-gated active catalytic pools of l03_pkig
(alpha) and l09_prkacb (beta). PRKACG has no pool. SUFU stays bound.
The marked complex is a new form that the IFT launch in l01_gli2_ift
does not take, so PKA now competes with ciliary entry for the same
basal complex. It is held for the CK1 and GSK3 events that follow
(R-HSA-5610718, R-HSA-5610730). No phosphatase is identified for
these sites here, so reversal is left out of this pulse.

Compare, at equal SMO and IFT launch capacity, tip GLI2 and GLI1
output in l12_pkd1l1 as cAMP drive varies. Implemented without
execution. Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_gli2_ift import basal
from runs.contributions.l03_pkig import active as pka_alpha
from runs.contributions.l09_prkacb import active as pka_beta
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PkaGliTwoMark(Component):
    source = (
        "R-HSA-5610717, PMID 19056373. Sum active alpha and beta "
        "catalytic equivalents as one retained catalyst. Pool the "
        "four transfers in one event of mean 4 T at unit kinase, "
        "ATP and substrate, limited by one ATP-dependent transfer, "
        "matching the lumped GSK3 marks in l12_apc_axin. Assumed "
        "and replaceable. Mg, water and protons buffered."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * (alpha + beta) * complexed * atp / 4,
                 per_cycle=[move(1, complexed, marked), move(4, atp, adp)],
                 publish_extent=True)


marked = cell.stock(cytosol, "sufu_gli2_pka_p4", U)
parts: tuple[Component, ...] = (
    PkaGliTwoMark(alpha=pka_alpha, beta=pka_beta, complexed=basal, marked=marked,
                  atp=atp_c, adp=adp_c).named("l09b_pka_gli2"),
)
# Marked counts one GLI2, one SUFU and four phosphates. Basal GLI2:SUFU
# keeps the policy published in l01_gli2_ift.
start: dict[Stock, Quantity] = {marked: 0 * U}

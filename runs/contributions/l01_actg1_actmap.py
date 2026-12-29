"""RHEA:74575, Q5BKX5, PMID 36173861. ACTMAP removes
acetylmethionine from cytoplasmic gamma-actin, exposing Glu
for NAA80. Supply nascent ACTG1 instead of processed input.
Vary NatB at fixed beta and gamma precursors and follow gamma
polymer and ACY1 substrate availability. Count one actin chain
through each stage and one ADP from folding to nucleotide exchange.
Full maturation spends two acetyl donors. The first acetyl group
leaves on methionine, the second stays on mature gamma-actin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_natb import InitiatorAcetylation, active as natb, donor, coa
from runs.contributions.l10_exchange import adp_c
from runs.contributions.l12_actmap import ActinProcessing, active, acetylmet
from runs.contributions.l12_actg1 import precursor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaInitiator(InitiatorAcetylation):
    source = (
        "Assume the same dilute NatB 1/(U^2 T) rate as ACTB. "
        "Resolve ADP loading separately after acetylation."
    )


class GammaFolding(Component):
    source = (
        "Use ADP-bound folded input as in l12_actg1. Assume rapid "
        "chaperone service, 1 T maturation at unit available ADP, "
        "with no assignment of nucleotide to the nascent chain."
    )
    chain: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    mature = cycle(rate=capture * chain * nucleotide,
                   per_cycle=[move(1, chain, folded), spend(1, nucleotide)])


class GammaProcessing(ActinProcessing):
    source = "Borrow ACTB cleavage at 1/(U T) with buffered water and permissive profilin."


nascent, primed, folded = states = tuple(cell.stock(cytosol, name, U) for name in (
    "actg1_initiator_unmodified", "actg1_acetylmet", "folded_actg1_acetylmet_adp",
))
parts: tuple[Component, ...] = (
    GammaInitiator(natb=natb, chain=nascent, folded=primed, acetyl=donor, released=coa),
    GammaFolding(chain=primed, nucleotide=adp_c, folded=folded),
    GammaProcessing(enzyme=active, immature=folded, exposed=precursor, released=acetylmet),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

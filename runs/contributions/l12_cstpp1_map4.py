"""PMID 34782749 (human RPE1), lower TPGC-dependent tubulin
polyglutamylation accompanies increased MAP4 recruitment. Use
accessible extended alpha tails as a reporter of local modification.
CSTPP1 reaches these tails through LRRC49, TPGS2, TTLL1 and TTLL6.
The chain threshold and release mechanism are hypotheses.

At matched mobile MAP4, replace preassembled TTLL1 with precursors
as in l12_tpgs2. Compare protected dimers and IFT loading with or
without free CSTPP1. Each release conserves one MAP4 and one dimer.
The tail reporter remains on its existing reference cohort.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_map4 import free, protected
from runs.contributions.l01_ttll13 import tri, tetra
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ttll6 import extended


class TailSensitiveRelease(Component):
    source = (
        "Assume a well-mixed lattice. Additional release tends toward "
        "the l01_map4 basal off rate at abundant extended tails. Half "
        "effect at half the 0.25 U reference cohort, no affinity fit."
    )
    bound: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    half = parameter(0.125 * U, within=(0.001, 1000))
    off = parameter(0.5 / T, nonnegative=True)
    release = cycle(rate=off * bound * (two + three + four) / (half + two + three + four),
                    per_cycle=[move(1, bound, lattice), form(1, soluble)], publish_extent=True)


parts: tuple[Component, ...] = (
    TailSensitiveRelease(bound=protected, lattice=polymer, soluble=free,
                         two=extended, three=tri, four=tetra),
    Access(pool=protected).named("map4_protected_access"),
)
start: dict[Stock, Quantity] = {}

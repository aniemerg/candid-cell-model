"""RH-10780. MDH1 also reduces 4-hydroxyphenylpyruvate.

The curated human catalytic activity of MDH1 (UniProt P40925,
RHEA:10780, PMIDs 2449162 and 3052244) is (2R)-2-hydroxy-3-(4-
hydroxyphenyl)propanoate plus NAD+ against 3-(4-hydroxyphenyl)pyruvate
plus NADH. l06_mdh1_side already gives MDH1 its 2-oxoglutarate side
reaction, and l05_tat makes cytosolic 4-hydroxyphenylpyruvate from
tyrosine, which l05_hpd carries on to homogentisate and l10_kmtb reads
as a competitor.

Here cytosolic MDH1 reduces it to the aromatic lactate, oxidizing one
NADH, and the reverse direction returns it. Another component sees
tyrosine carbon held as the lactate instead of reaching homogentisate
through HPD,
a third demand on cytosolic MDH1 beside oxaloacetate and
2-oxoglutarate, and one more NADH consumer in the cytosol, so the
malate-aspartate shuttle and lactate dehydrogenase see less of it.
The lactate itself has no further consumer here: what becomes of it,
and whether a reductase returns it faster than MDH1 does, is unknown,
not zero.

Rates. The two papers establish the activity and the direction; no
constant is taken from them. The dilute coefficient of the
oxaloacetate reaction in l10_acly is reduced a hundredfold for this
non-preferred aromatic substrate, an assumption, and the reverse
direction is given a tenth of that, the forward bias l03_mdh2_side
and l06_mdh1_side use for their own side reactions.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_tat import hpp
from runs.contributions.l10_acly import mdh1, nad, nadh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AromaticReduction(Component):
    source = (
        "PMIDs 2449162 and 3052244 for the activity and direction, no "
        "rate. Assumed 0.005/(U^2 T) forward, a hundredth of the "
        "l10_acly oxaloacetate coefficient, and a tenth of that in "
        "reverse. Buffer protons; the R enantiomer is the only form "
        "tracked, as the reaction states."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    forward = parameter(0.005 / (U * U * T), nonnegative=True)
    back = parameter(0.0005 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=forward * enzyme * keto * donor,
                   per_cycle=[move(1, keto, acid), move(1, donor, spent)], publish_extent=True)
    oxidize = cycle(rate=back * enzyme * acid * spent,
                    per_cycle=[move(1, acid, keto), move(1, spent, donor)], publish_extent=True)


acid = cell.stock(cytosol, "r_2_hydroxy_3_4_hydroxyphenyl_propanoate", U)
parts: tuple[Component, ...] = (
    AromaticReduction(enzyme=mdh1, keto=hpp, acid=acid, donor=nadh,
                      spent=nad).named("l03_mdh1_aromatic_reduction"),
)
# Cytosolic 4-hydroxyphenylpyruvate keeps its policy with its owner in
# l05_tat, cytosolic NAD(H) theirs in l10_acly. Illustrative: pulse
# tyrosine with TAT present and compare the aromatic lactate with the
# NADH left for the shuttle.
start: dict[Stock, Quantity] = {acid: 0 * U}

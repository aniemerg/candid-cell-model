"""R-HSA-8953461, the MCUB input. MCUB (Q9NWR8) joins MCU chains
and takes them out of the conducting uniporter.

l03_mcu builds the pore in its MCUB-free limit and l03_smdt1,
l02_micu1 and l03_micu3 add EMRE and the sensors. MCUB was absent.
PMID 23900286 (HeLa cells, planar bilayers): MCUb is incorporated
into the MCU oligomer, forms no calcium-permeable channel itself,
sharply lowers the chance of channel activity when coexpressed and
reduces agonist-evoked mitochondrial calcium rises. PMID 31533452
(MCUB knockout cells and inducible cardiac mouse): MCUB displaces
MCU from the functional complex, lowers MICU1/MICU2 association and
cooperative activation, and its incorporation rises under stress.

An MCUB chain pairs with a free MCU chain. The mixed dimer closes
with an MCU dimer into a 3:1 tetramer or with another mixed dimer
into a 2:2 tetramer. Neither receives EMRE or a sensor pair here
and neither conducts, the dominant-negative limit. Limiting
partner: free MCU chains and dimers, which l03_mcu would have made
into pores. Seen elsewhere: fewer empty tetramers reach the EMRE
steps, so active channels and matrix calcium entry in l03_uniporter
fall, and EMRE and MICU pairs left without a pore stay longer in
reach of m-AAA capture (PMID 27642048) and MCUR1. At equal MCU
message vary MCUB message and compare active channels, matrix
calcium and retired EMRE.

Counts: MCUB is precursor states + chain + mixed dimer + one per
3:1 tetramer + two per 2:2 tetramer. MCU gains one per mixed
dimer, three per 3:1 and two per 2:2 tetramer.

Measured: incorporation, no conductance of MCUB alone, loss of
uptake and of sensor association. Assumed: the same contact
strength as MCU with MCU, so 2 x 0.5/(U T) for unlike partners,
zero conductance and no EMRE on any mixed tetramer, no MCUB
self-pairing and no exchange into finished pores. MCUB supply is
optional: its message starts empty and no transcription is
modeled. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mcu import chain, pair
from runs.contributions.l03_uqcrq import membrane_pulse
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MixedPoreAssembly(Component):
    source = (
        "Q9NWR8 with Q8NE86. PMID 23900286 for hetero-oligomers "
        "without conductance, PMID 31533452 for displaced MCU. "
        "Borrow the 0.5/(U T) pairing of l03_mcu, doubled for "
        "unlike partners. MCU chain and dimer policies are in "
        "l03_mcu."
    )
    chain: Stock = reads_amount(U)
    variant: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    three_one: Stock = reads_amount(U)
    two_two: Stock = reads_amount(U)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    hetero = cycle(rate=2 * binding * chain * variant,
                   per_cycle=[spend(1, chain), spend(1, variant), form(1, mixed)],
                   publish_extent=True)
    poison = cycle(rate=2 * binding * mixed * pair,
                   per_cycle=[spend(1, mixed), spend(1, pair), form(1, three_one)],
                   publish_extent=True)
    double = cycle(rate=binding * mixed * mixed,
                   per_cycle=[spend(2, mixed), form(1, two_two)],
                   publish_extent=True)


variant, mixed, three_one, two_two = states = tuple(
    cell.stock(matrix, name, U) for name in (
        "mcub_monomer", "mcu_mcub_dimer", "mcu3_mcub1_tetramer", "mcu2_mcub2_tetramer",
    )
)
pulse, initial = membrane_pulse("mcub", variant)
parts: tuple[Component, ...] = (
    *pulse,
    MixedPoreAssembly(chain=chain, variant=variant, pair=pair, mixed=mixed,
                      three_one=three_one, two_two=two_two).named("l08b_mcub_mixed_pore"),
)
start: dict[Stock, Quantity] = {**initial, **{s: 0 * U for s in states}}

"""GP-Q8IYU8-0051560. Channels without the MICU pair take calcium at low load.

PMID 32494073 is the primary evidence behind the MICU2 annotation for
mitochondrial calcium ion homeostasis. The gatekeeping role it supports
is that the MICU1:MICU2 pair holds the uniporter shut below a threshold
of intermembrane calcium; a channel that has no pair conducts at
resting levels instead.

l02_micu1 builds the pair and hands it to MCU:EMRE, l03_micu1 and
l03_micu2 deliver the two subunits, and l03_smdt1 assembles EMRE and
keeps a MICU-free cohort, mcu_three_emre_without_micu, whose flux it
explicitly set aside. l03_uniporter then gates one regulated pool with
a Hill-4 threshold at 1 U. So MICU2 supply changed how many regulated
channels formed but never what an unregulated one does.

Here the MICU-free cohort takes calcium with the same permeability and
the same two drive equivalents per ion, but at a tenfold lower
threshold. Another component sees MICU2 become a brake: with the pair
scarce, bare channels leak intermembrane calcium into the matrix at
resting load, which spends electrical drive that ATP synthase would
otherwise use, and raises matrix calcium for PDP1 dephosphorylation of
PDC and for the calcium-sensitive OGDH step. With MICU2 plentiful the
bare pool is converted to sensor acceptors and the leak closes.

Limits. The tenfold threshold shift is assumed: the abstract supports
the direction, not the size, and this cell's U is not mapped to a
calcium concentration. The bare cohort starts empty in l03_smdt1, so
the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_smdt1 import bare
from runs.contributions.l03_uniporter import calcium, matrix_calcium
from runs.contributions.l10_respiration import gradient


class MicuFreeEntry(Component):
    source = (
        "PMID 32494073 for the gatekeeping direction. The permeability, "
        "the Hill-4 shape and the two drive equivalents per divalent ion "
        "are those of MatrixCalciumEntry in l03_uniporter, written out "
        "rather than inherited so that the electrical gradient keeps the "
        "single share policy declared there. Assumed: a 0.1 U half "
        "point, a tenth of the regulated threshold. No absolute voltage "
        "or local volume is inferred, and chemical buffering is ignored."
    )
    channels: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    half = parameter(0.1 * U, within=(0.001, 1000))
    permeability = parameter(0.2 / (U * U * T), nonnegative=True)
    _fourth = outside * outside * outside * outside
    _gate = _fourth / (_fourth + half * half * half * half)
    uptake = cycle(
        rate=permeability * channels * outside * drive * _gate,
        per_cycle=[spend(1, outside), spend(2, drive), form(1, inside)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = (
    MicuFreeEntry(channels=bare, outside=calcium, inside=matrix_calcium,
                  drive=gradient).named("l03_micu_free_calcium_entry"),
)
# The bare cohort keeps its policy and conversion in l03_smdt1, the
# intermembrane pool its policy in l03_vdac_ca and the gradient its share
# in l03_uniporter. Illustrative: hold EMRE constant, vary MICU2 message
# and compare matrix calcium, PDC activity and ATP output.
start: dict[Stock, Quantity] = {}

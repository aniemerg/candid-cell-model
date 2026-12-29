"""MAR08515, nonpolarized SLC5A8 cohort sharing the pyruvate bath.

Follow LDH and pump demand with and without lactate at fixed pyruvate.
Each uptake transfers two sodium ions, one more than in the separate
polarized SMCT2 filtrate pulse. Compare the MCT1 proton balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_mct1 import lactate, outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_smct1 import active, outside as pyruvate


class SodiumLactateEntry(Component):
    source = (
        "PMID 17526579 SMCT1 oocyte flux and charge support 2:1 "
        "sodium:lactate over the 1:1 reconstruction. Borrow SMCT1 "
        "pyruvate dilute coefficient 0.05/(U³ T). Assume 1 U lactate "
        "and pyruvate saturation scales, with pyruvate priority as "
        "its established low-load flux is unchanged. Inward pulse only."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.05 / (U * U * U * T), nonnegative=True)
    uptake = cycle(
        rate=activity * carrier * no * no * bath * half / (half + bath + competitor),
        per_cycle=[move(2, no, ni), move(1, bath, cyt)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    SodiumLactateEntry(carrier=active, bath=outside, cyt=lactate, competitor=pyruvate,
                       no=sodium_out, ni=sodium_in),
)
start: dict[Stock, Quantity] = {}

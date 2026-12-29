"""P12235 RHEA:34999. PMID 23173940 measured ATP uptake for human
AAC1 as a fusion in heterologous membranes. Km 23.7 micromolar and
Vmax 14.6 nmol/min/mg are not a matrix export calibration. Assume
a muscle-like ANT1 pulse alongside the existing SLC25A5 contribution.
Count functional carrier equivalents after TIMM22 insertion only.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_timm9 import TIMCarrierDelivery, slots, timm22
from runs.contributions.l10_exchange import atp_m, adp_m, atp_c, adp_c
from runs.contributions.l10_respiration import gradient
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ANT1Exchange(Component):
    source = (
        "Polarized export interval with rapid IMS exchange and constant "
        "free nucleotide fractions. One net negative charge exits per "
        "swap, costing one electrical drive equivalent. Assume 1 U "
        "half responses for both substrates and drive. Choose 1.6/T "
        "so unit inputs give 0.2 U/T as for SLC25A5."
    )
    carrier: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    inside_atp: Stock = reads_amount(U)
    outside_adp: Stock = reads_amount(U)
    outside_atp: Stock = reads_amount(U)
    inside_adp: Stock = reads_amount(U)
    turnover = parameter(1.6 / T, nonnegative=True)
    swap = cycle(
        rate=turnover * carrier * drive / (1 * U + drive)
             * inside_atp / (1 * U + inside_atp) * outside_adp / (1 * U + outside_adp),
        per_cycle=[spend(1, inside_atp), spend(1, outside_adp), spend(1, drive),
                   form(1, outside_atp), form(1, inside_adp)],
        publish_extent=True,
    )


precursor, held, engaged, active = (
    cell.stock(matrix, name, U) for name in (
        "ims_slc25a4_precursor", "tim_bound_slc25a4", "timm22_slc25a4", "inserted_ant1",
    )
)
delivery = TIMCarrierDelivery(free=slots, client=precursor, held=held, gate=timm22,
                              engaged=engaged, inserted=active).named("ant1_import")
transport = ANT1Exchange(carrier=active, drive=gradient, inside_atp=atp_m, outside_adp=adp_c,
                         outside_atp=atp_c, inside_adp=adp_m)
parts: tuple[Component, ...] = (
    delivery, transport,
    synthesis(precursor, 0 * U / T, source="Optional ANT1 translation and TOM presentation."),
    degradation(active, 0.05 / T, source="Borrow SLC25A26 mean residence of 20 T."),
)
# Compare 0 vs 1 U precursor during respiratory supply. Include held
# and engaged in shared site balances. Each swap preserves ATP + ADP
# on each side and changes ATP available to cytosolic pumps.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, held, engaged, active)}

"""Optional motile cilium. Keep beat demand separate from IFT and dynein-1.

CPX-8163 Description, ECO:0005547. Count functional spoke sets in U,
leaving unresolved (0) subunit multiplicities open. PMID 1387971:
isolated Chlamydomonas axonemes lacking spokes had slower sliding.
Borrow the direction only. Increased ATP turnover per unit time at
constant load and coupling is a hypothesis, not a measured human rate.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BeatDemand(Component):
    source = (
        "Assume rapid nucleotide exchange with cytosol, one ADP per ATP, "
        "implicit phosphate. Choose basal demand one quarter of reference "
        "pump demand at 1 U motor, doubled at 1 U spoke sets. Local linear "
        "approximation for 0 to 1 U spokes. No inference of beat frequency."
    )
    motor: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    basal = parameter(0.15 / (U * T), nonnegative=True)
    gain = parameter(1 / U, nonnegative=True)
    hydrolysis = flow(
        source=atp, target=adp, rate=basal * motor * atp * (1 + gain * regulator),
        publish_total=True,
    )


precursor = cell.stock(cytosol, "axonemal_dynein_precursor", U)
motor = cell.stock(cytosol, "axonemal_dynein_active", U)
spokes = cell.stock(cytosol, "motile_cilium_spoke_sets", U)
beat = BeatDemand(motor=motor, regulator=spokes, atp=atp_c, adp=adp_c)
supply = synthesis(precursor, 0 * U / T, source=(
    "Default no motile axoneme. For sustained beating use 0.05 U/T precursor "
    "supply with 1 U initial motor, 0.05 U precursor, 1 U TTC12 and compare 0 vs 1 U stable spoke sets."
))
loss = degradation(motor, 0.05 / T, source="Assume slow active arm replacement over 20 T.")
parts: tuple[Component, ...] = (beat, supply, loss)
start: dict[Stock, Quantity] = {precursor: 0 * U, motor: 0 * U, spokes: 0 * U}

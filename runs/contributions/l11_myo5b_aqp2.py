"""MYO5B on Rab11A-FIP2 returns compartment-held AQP2 to the PKA reserve.

Supply AQP2 tetramers held in a Rab11-positive recycling compartment.
Compare the insertion-competent reserve, apical pores and cell water
with MYO5B or Rab11A-FIP2 present or absent at equal PKA. The loaded
carrier holds one motor, one Rab11A-GTP, one FIP2 and one tetramer.
The same motor serves spine GluA2 and Rab8A NHE3 carriers. Count
tetramers once across compartment, carrier, reserve and a quarter of
the pores. Implemented without execution. No behavior was exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l08_aqp2 import reserve
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_myo5b import adaptor, fip, motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RecyclingCompartmentExit(Component):
    source = (
        "R-HSA-432237 catalyst MYO5B Q9ULV0, cargo AQP2 P41181. "
        "PMID 17156409 (measured, rat kidney, CD8 cells, primary "
        "principal cells): myosin Vb sits with AQP2 at rest and at "
        "the membrane after vasopressin, Rab11 is on AQP2 vesicles, "
        "and a dominant-negative myosin Vb tail or Rab11-FIP2 lacking "
        "its C2 domain condenses AQP2 in a Rab11-positive compartment "
        "and abolishes the shuttle. PMID 12194985 and PMID 9227644 "
        "(measured, MDCK and LLC-PK1): Ser256 phosphorylation is "
        "required for apical expression, which stays the PKA step of "
        "l08_aqp2. So place the motor before that step. It moves a "
        "compartment-held cohort into the insertion-competent "
        "reserve and is not gated by PKA here. The existing direct "
        "return of retrieved pores to the reserve is kept as an "
        "unresolved bypass. Use the cell's one MYO5B pool and the "
        "Rab11A-FIP2 adaptor of l11_myo5b, whose supply, loss and "
        "sharing stay there. Assume one motor and adaptor per "
        "tetramer carrier, and borrow the spine route's unit capture "
        "and one effective ATP per filament-dependent trip. Hepatocyte "
        "MYO5B half-lives 60.083 and 43.888 h (PMID 29449567 Data 2 "
        "row 2870) are not mapped to T. The compartment cohort is an "
        "optional input, its size in a principal cell is not set."
    )
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    fip: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    trip = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * motor * adaptor * cargo,
                 per_cycle=[move(1, cargo, loaded), spend(1, motor), spend(1, adaptor)])
    deliver = cycle(rate=trip * loaded * track * atp,
                    per_cycle=[move(1, loaded, target), form(1, motor), form(1, switch), form(1, fip),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


held = cell.stock(cytosol, "rab11_compartment_aqp2_tetramers", U)
loaded = cell.stock(cytosol, "myo5b_rab11a_fip2_aqp2", U)
parts: tuple[Component, ...] = (
    RecyclingCompartmentExit(motor=motor, adaptor=adaptor, cargo=held, loaded=loaded, track=filament,
                             target=reserve, switch=rab, fip=fip, atp=atp_c, adp=adp_c,
                             pi=phosphate_c).named("l11_myo5b_aqp2_shuttle"),
)
start: dict[Stock, Quantity] = {held: 0 * U, loaded: 0 * U}

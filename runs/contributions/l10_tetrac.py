"""MAR02615. Supply a finite ER-accessible Tetrac fraction in
the optional hepatic UGT1A1 cohort. Compare bilirubin diglucuronide
formation and UDP recycling at matched SLC35D1 input. Each conjugate
retains four iodines and consumes one glucuronate. No T4 conversion
or subsequent export assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_bilirubin import enzyme, lumen, udp, er, mono
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TetracConjugation(Component):
    source = (
        "PMC3887458 ref 198 reports predominant acyl glucuronidation "
        "in human liver. Use P22309 per Human-GEM as an isoform "
        "hypothesis. Borrow 1/T and pigment competition from "
        "l08_bilirubin, assume 1 U Tetrac midpoint and trace Tetrac "
        "so reverse effects on pigment binding are negligible."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pigment: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * active * donor / (1 * U + donor)
    transfer = cycle(rate=_available * substrate / (1 * U + substrate + 5 * (pigment + ester)),
                     per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


tetrac = cell.stock(cytosol, "er_tetraiodothyroacetate", U)
glucuronide = cell.stock(cytosol, "er_tetrac_acyl_glucuronide", U)
parts: tuple[Component, ...] = (
    TetracConjugation(active=enzyme, substrate=tetrac, product=glucuronide, donor=lumen,
                      spent=udp, pigment=er, ester=mono),
)
start: dict[Stock, Quantity] = {tetrac: 0 * U, glucuronide: 0 * U}

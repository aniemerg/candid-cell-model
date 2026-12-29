"""MAR02615 and MAR02619. Supply finite ER-accessible Tetrac and Triac fractions in
the optional hepatic UGT1A1 cohort. Compare bilirubin diglucuronide
formation and UDP recycling at matched SLC35D1 input. Each conjugate
retains its three or four iodines and consumes one glucuronate. No T4 conversion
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
    triiodo: Stock = reads_amount(U)
    tri_product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pigment: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _available = turnover * active * donor / (1 * U + donor)
    # PMC3887458 also reports Triac acyl glucuronidation. Assume
    # equal kinetics for the two trace acceptors sharing these sites.
    _rate = _available / (1 * U + substrate + triiodo + 5 * (pigment + ester))
    tri_transfer = cycle(rate=_rate * triiodo,
                         per_cycle=[move(1, triiodo, tri_product), move(1, donor, spent)],
                         publish_extent=True)
    transfer = cycle(rate=_rate * substrate,
                     per_cycle=[move(1, substrate, product), move(1, donor, spent)], publish_extent=True)


tetrac = cell.stock(cytosol, "er_tetraiodothyroacetate", U)
glucuronide = cell.stock(cytosol, "er_tetrac_acyl_glucuronide", U)
triac = cell.stock(cytosol, "er_triiodothyroacetate", U)
tri_ester = cell.stock(cytosol, "er_triac_acyl_glucuronide", U)
parts: tuple[Component, ...] = (
    TetracConjugation(active=enzyme, substrate=tetrac, product=glucuronide, donor=lumen,
                      triiodo=triac, tri_product=tri_ester,
                      spent=udp, pigment=er, ester=mono),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (tetrac, glucuronide, triac, tri_ester)}

"""MAR11479. At matched BCAT1 input vary NADH availability and
compare KIV entry to matrix BCKDH with and without the minor LDH
activity. Retain one C5 and one cytosolic NAD(H) per exchange.
Keep L-hydroxyisovalerate separate from any LDHD substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ldh4 import active, nad, nadh
from runs.contributions.l10_bcat_val import cytosolic
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KetoisovalerateExchange(Component):
    source = (
        "PMID 26014429 Supplementary Table 1 LDH in vitro KIV "
        "kcat/Km about 1/3000 of pyruvate. Transfer ratio to dilute "
        "A3B1 l06_ldh4 0.5/(U² T) as an assumption. Borrow pyruvate "
        "oxidation ratio 1.11e-4 at pH 7 for the uncalibrated reverse "
        "direction. Assume L stereoselectivity and buffered protons."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    activity = parameter((0.5 / 3000) / (U * U * T), nonnegative=True)
    ratio = parameter(0.000111, nonnegative=True)
    reduce = cycle(rate=activity * enzyme * keto * nadh,
                   per_cycle=[move(1, keto, hydroxy), move(1, nadh, nad)], publish_extent=True)
    oxidize = cycle(rate=ratio * activity * enzyme * hydroxy * nad,
                    per_cycle=[move(1, hydroxy, keto), move(1, nad, nadh)], publish_extent=True)


hydroxy = cell.stock(cytosol, "l_2_hydroxyisovalerate", U)
parts: tuple[Component, ...] = (
    KetoisovalerateExchange(enzyme=active, keto=cytosolic, hydroxy=hydroxy, nad=nad, nadh=nadh),
)
start: dict[Stock, Quantity] = {hydroxy: 0 * U}

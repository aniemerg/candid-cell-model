"""At matched hydroxypyruvate compare GLYCTK substrate and NADH
use during an LDH-A4 pulse. Retain S-glycerate separately from the
D-glycerate supplied by GRHPR. Each reduction conserves C3 and NAD(H).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_ldha import active
from runs.contributions.l06_grhpr import substrate
from runs.contributions.l06_ldh4 import nad, nadh
from runs.contributions.l10_pyruvate import pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HydroxypyruvateDiversion(Component):
    source = (
        "Human-GEM MAR01453. Recombinant human LDHA hydroxypyruvate "
        "reduction PMID 16198644. Borrow l03_ldha NADH midpoint "
        "16.38/53.91 U and assume secondary substrate turnover 0.2/T "
        "at saturation, one tenth the primary scale. Use 1 U ketoacid "
        "midpoints, dilute hydroxypyruvate and buffered protons."
    )
    tetramer: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    turnover = parameter(0.2 / T, nonnegative=True)
    kh = parameter((16.38 / 53.91) * U, within=(0.001, 1000))
    reduce = cycle(
        rate=turnover * tetramer * hydroxy / (1 * U + hydroxy + competitor) * reduced / (kh + reduced),
        per_cycle=[move(1, hydroxy, product), move(1, reduced, oxidized)], publish_extent=True,
    )


glycerate = cell.stock(cytosol, "s_glycerate", U)
route = HydroxypyruvateDiversion(tetramer=active, hydroxy=substrate, competitor=pyruvate,
                                 product=glycerate, reduced=nadh, oxidized=nad)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {glycerate: 0 * U}

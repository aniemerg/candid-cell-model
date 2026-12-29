"""MAR04418 and RHEA:17975. At matched PNP or SLC23A3 input
compare IMP delivery to IMPDH1 against XDH oxidation. Count one base
and one PRPP per new IMP plus one PPi. Restrict to low guanine and
low PPi. The guanine branch in l02_hprt1 shares enzyme and PRPP
but does not explicitly compete at the base binding site.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_hprt1 import active, prpp, ppi
from runs.contributions.l09_ada2 import base
from runs.contributions.l12_impdh1 import imp


class HypoxanthineRecovery(Component):
    source = (
        "UniProt human P00492 Km 0.45 µM hypoxanthine and 31 µM "
        "PRPP. Assume 1 and 100 µM/U respectively, separable initial "
        "saturation, buffered Mg and 1/T maximal turnover comparable "
        "to unit-input GPRT flux. Use existing PRPP allocation."
    )
    enzyme: Stock = reads_amount(U)
    purine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    salvage = cycle(
        rate=turnover * enzyme * purine / (0.45 * U + purine) * donor / (0.31 * U + donor),
        per_cycle=[move(1, purine, product), move(1, donor, released)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    HypoxanthineRecovery(enzyme=active, purine=base, donor=prpp, product=imp, released=ppi),
)
start: dict[Stock, Quantity] = {}

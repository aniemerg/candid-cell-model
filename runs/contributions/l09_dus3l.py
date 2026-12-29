"""Optional terminal D47 step for a cytosolic tRNA-Tyr subset.

R03 Q96G46 row 610822 IDA, human DUS3L work PMC8551019 supports
the position-47 region on many cytoplasmic tRNAs. Use a U47-bearing
Tyr cohort as a proxy motivated by yeast Dus3 specificity discussed
there. Assume earlier processing, including D16 and D17, complete.
No claim that D47 is universally required for charging. Allow slow
entry of unmodified molecules and preserve existing DUS1L delivery.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l05_dtd1 as tyr, l05_txnrd1 as redox
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class D47Supply(Component):
    source = (
        "Q96G46 EC 1.3.1.89. Borrow l04_dus1l single-site reductive "
        "law with one NADPH per site and bound flavin retained. Assume "
        "a 1 T route at 0.25 U enzyme and unit NADPH versus a slower "
        "4 T bypass. Both feed the same charging pool without a change "
        "to its kinetics. The bypass ratio is a sensitivity parameter."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(4 / (U * U * T), nonnegative=True)
    bypass = parameter(0.25 / T, nonnegative=True)
    modify = cycle(rate=activity * enzyme * precursor * reduced,
                   per_cycle=[spend(1, precursor), spend(1, reduced), form(1, oxidized), form(1, carrier)],
                   publish_extent=True)
    direct = flow(source=precursor, target=carrier, rate=bypass * precursor, publish_total=True)


enzyme = cell.stock(cytosol, "active_dus3l", U)
precursor = cell.stock(cytosol, "tyr_trna_before_d47", U)
supply = D47Supply(enzyme=enzyme, precursor=precursor, carrier=tyr.free,
                   reduced=redox.nadph, oxidized=redox.nadp)
parts: tuple[Component, ...] = (
    supply, Access(pool=precursor).named("tyr_u47_access"),
    synthesis(enzyme, 0.025 * U / T, source="Assume balanced 0.25 U supply as for DUS1L."),
    degradation(enzyme, 0.1 / T, source="Assume 10 T mean enzyme lifetime."),
)
# At equal precursor pulse compare YARS1 output. The precursor deficit
# equals the sum of modify extent and direct entry, only the former costs NADPH.
start: dict[Stock, Quantity] = {enzyme: 0.25 * U, precursor: 0 * U}

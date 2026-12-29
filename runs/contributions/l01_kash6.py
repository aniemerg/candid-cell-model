"""CPX-9541, nine SUN2 and six IRAG2 per selected assembly.
PMID 38291267 SUN1-KASH6 structures motivate a 6:6 intermediate
by analogy. No claim of prevalence in native human envelope.
In a coexpression pulse normalize each l01_sun2 functional set to
one trimer. Compare SYNE2G cable recruitment across IRAG2 input.
Count two and three trimers in intermediate and complete, and six
IRAG2 in each. Separate preassembled SYNE4 cohort remains intact.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sun2 import sun
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KashSixAssembly(Component):
    source = (
        "Assume IRAG2 available in six-chain equivalents and cooperative "
        "capture of two SUN2 trimers before addition of a third. Match "
        "lamina 0.6/T unit encounter and 0.2/T escape per step, with "
        "unresolved local geometry. Stable subunits over the pulse."
    )
    trimer: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    nucleate = parameter(0.6 / (U * U * T), nonnegative=True)
    complete = parameter(0.6 / (U * T), nonnegative=True)
    off = parameter(0.2 / T, nonnegative=True)
    pair = cycle(rate=nucleate * trimer * trimer * cargo,
                 per_cycle=[move(1, cargo, core), spend(2, trimer)])
    split = cycle(rate=off * core, per_cycle=[move(1, core, cargo), form(2, trimer)])
    join = cycle(rate=complete * core * trimer, per_cycle=[move(1, core, full), spend(1, trimer)],
                 publish_extent=True)
    leave = cycle(rate=off * full, per_cycle=[move(1, full, core), form(1, trimer)])


cargo, core, full = (
    cell.stock(cytosol, name, U) for name in
    ("envelope_irag2_six_chain_sets", "sun2_irag2_6_6", "cpx9541_sun2_irag2_9_6")
)
parts: tuple[Component, ...] = (
    Access(pool=sun).named("sun2_trimer_access"),
    Access(pool=core).named("sun2_kash6_core_access"),
    KashSixAssembly(trimer=sun, cargo=cargo, core=core, full=full),
)
start: dict[Stock, Quantity] = {cargo: 0 * U, core: 0 * U, full: 0 * U}

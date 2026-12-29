"""One depolarized window for the KCNA10 cohort.

Q16322 GO:0005221 TAS 445634 and GO:0005249. Human KCNA10 in oocytes
(PMID 10836990) had half activation near +3.5 mV. Use equal basal opening
and closing at that illustrative clamp. Coexpression with KCNA4B increased
cAMP sensitivity in oocytes (PMID 12060596). Transfer the direction only
to a cohort with permissive accessory availability. No sequestration of
cAMP or inference of a specific binding site. No voltage trajectory.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l06_adrb1 import camp
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclicPotassiumGate(Component):
    source = (
        "Assume conserved pore subunits during the pulse, tetramer commitment "
        "and rapid delivery. One T assembly at unit input, 2/T closure and "
        "permeability as for l08_kcnd3. Assume cAMP doubles maximal opening "
        "rate with 0.5 U midpoint. Outward drive fixed. Follow l10_nak pump work."
    )
    free: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    conducting: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.25 / T, nonnegative=True)
    basal = parameter(2 / T, nonnegative=True)
    midpoint = parameter(0.5 * U, within=(0.001, 1000))
    closure = parameter(2 / T, nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * free, per_cycle=[spend(4, free), form(1, closed)])
    activate = flow(source=closed, target=conducting,
                    rate=basal * closed * (1 + signal / (signal + midpoint)))
    close_gate = flow(source=conducting, target=closed, rate=closure * conducting)
    efflux = flow(source=inside, target=outside, rate=permeability * conducting * inside,
                  publish_total=True)


free = cell.stock(cytosol, "available_kcna10", U)
closed = cell.stock(cytosol, "closed_kcna10_tetramer", U)
conducting = cell.stock(cytosol, "conducting_kcna10_tetramer", U)
gate = CyclicPotassiumGate(free=free, closed=closed, conducting=conducting, signal=camp,
                            inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (gate,)
# Optional pore cohort. Free + 4 times both channel states tracks supplied subunits.
start: dict[Stock, Quantity] = {free: 0 * U, closed: 0 * U, conducting: 0 * U}

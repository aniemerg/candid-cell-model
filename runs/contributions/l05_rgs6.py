"""O14775 PMID 10521509 purified RGS6-Gbeta5 accelerates G alpha o
hydrolysis. Use the same short GNB5 folding cohort as RGS7.
Extend the assumed RGS7 handoff order to RGS6, with unit encounter
and 1 T release. Return one CCT and keep the dimer intact. Assume
rapid membrane access and the unliganded GPR158 reset scale. Compare
glycine-sensitive reset at fixed folded supply. Each catalytic event
retains GDP on GNAO1 and releases one phosphate. Water buffered."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.protein_turnover import degradation
from runs.contributions.l02_gnb5 import folded, cct, phosphate_c
from runs.contributions.l11_gnao1 import active, resting
from runs.contributions.l09_turnover import Access


class RgsSixAssembly(Component):
    source = __doc__
    regulator: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    cage: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=capture * folded * regulator,
                    per_cycle=[move(1, folded, held), spend(1, regulator)])
    deliver = cycle(rate=release * held,
                    per_cycle=[move(1, held, dimer), form(1, cage)], publish_extent=True)
    hydrolyze = cycle(rate=activity * dimer * loaded,
                      per_cycle=[move(1, loaded, resting), form(1, pi)], publish_extent=True)


regulator = cell.stock(cytosol, "free_rgs6", U)
held = cell.stock(cytosol, "rgs6_gnb5_cct", U)
dimer = cell.stock(cytosol, "rgs6_gnb5", U)
reaction = RgsSixAssembly(
    regulator=regulator,
    held=held,
    dimer=dimer,
    folded=folded,
    cage=cct,
    loaded=active,
    resting=resting,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=folded).named("folded_gnb5_access"),
    degradation(dimer, 0.05 / T, source="Borrow 20 T active GPR158 lifetime."),
)
start: dict[Stock, Quantity] = {
    regulator: 0 * U,
    held: 0 * U,
    dimer: 0 * U,
}

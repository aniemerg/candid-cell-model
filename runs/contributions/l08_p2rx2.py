"""Q9UBL9. PMC13048242 cryo-EM of human P2X2/3 assemblies
supports both 1:2 and 2:1 compositions. Assume equal assembly
coefficients, with composition set by supply. Share P2X2 with
the P2X2/6 cohort and P2X3 with its desensitizing homomer.

Compare PMCA recovery and free ATP at fixed VNUT release. Include
two ATP per open heteromer and three per occupied P2X3 homomer.
For each mixed composition count both closed and open trimers
with the corresponding chain weights. Omit loss over this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_p2rx6 import two
from runs.contributions.l06_p2rx1 import atp
from runs.contributions.l08_p2rx3 import subunit as three
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MixedGate(Component):
    source = (
        "Borrow P2X2/6 rates, two-site P2X2 activation (PMID 22828800) "
        "and calcium-only tracer under inward drive. Approximate slow "
        "desensitization by reversible occupancy over a short pulse."
    )
    majority: Stock = reads_amount(U)
    minority: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    assembly = parameter(1 / (3 * U * U * T), nonnegative=True)
    gating = parameter(4 / (U * U * T), nonnegative=True)
    closure = parameter(1 / T, nonnegative=True)
    passage = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * majority * majority * minority,
                     per_cycle=[spend(2, majority), spend(1, minority), form(1, closed)])
    bind = cycle(rate=gating * closed * ligand * ligand,
                 per_cycle=[move(1, closed, opened), spend(2, ligand)])
    release = cycle(rate=closure * opened, per_cycle=[move(1, opened, closed), form(2, ligand)])
    conduct = flow(source=external, target=internal, rate=passage * opened * external,
                   publish_total=True)


c12, o12, c21, o21 = (
    cell.stock(cytosol, "p2x23_" + state, U)
    for state in ("closed12", "open12", "closed21", "open21")
)
parts: tuple[Component, ...] = (
    MixedGate(majority=three, minority=two, closed=c12, opened=o12, ligand=atp,
              external=bath, internal=calcium).named("p2x23_one_two"),
    MixedGate(majority=two, minority=three, closed=c21, opened=o21, ligand=atp,
              external=bath, internal=calcium).named("p2x23_two_one"),
    Access(pool=two).named("p2x2_access"), Access(pool=three).named("p2x3_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (c12, o12, c21, o21)}

"""TRPM4 carries Ca-triggered Na entry and needs PI(4,5)P2 to resensitize.

Reactome R-HSA-3295580 "TRPM4,5 transport extracellular Na+ to cytosol"
(human release 99, under R-HSA-3295583 TRP channels) names TRPM4 and TRPM5.
Only TRPM5 is present in this cell (l08_trpm5, built on the event's other
reference PMID 14634208). TRPM4 Q8TD43 is the distinct leg added here.

Measured, from the event's reference: Launay et al., Cell 109:397-407 (2002),
PMID 12015988, HEK293 cells expressing human TRPM4b, whole-cell and
inside-out patches. TRPM4b is a Ca-activated cation channel that passes
monovalent cations and is not permeable to Ca itself, so the trigger does
not cross its own pore; it desensitizes during sustained internal Ca. Borrow
the reported submicromolar whole-cell half-activation, about 0.4 uM internal
Ca, and keep the cell's existing 1 uM/U mapping from l08_trpm5, giving
0.4 U. The half-activation in excised patches rises by orders of magnitude
as the patch runs down, so this is a context-bound number, not a constant.

Borrowed and conditional: Nilius et al., EMBO J (2006), inside-out patches
from HEK293 cells expressing human TRPM4, report that PI(4,5)P2 restores Ca
sensitivity after rundown and that lipid removal desensitizes the channel.
Recovery from the desensitized state is therefore made conditional on free
surface PI(4,5)P2 (l05_bdkrb2 `surface_pi45p2`), with half-maximal recovery
assumed at 0.5 U free lipid. The lipid is a reversibly bound cofactor, not a
substrate: it is read, never spent, so this route adds no draw on that pool
and no second allocation policy (the single policy lives with the
declaration in l05_bdkrb2). This is the one place TRPM4 differs in form from
the existing TRPM5 route, which has no lipid term.

What changes and what another component sees. Bath sodium falls while
cytosolic sodium rises, on the shared l10_nak pools, so the delivered cargo
is taken up by the Na/K pump there: three Na out per ATP, which debits the
shared cytosolic ATP and raises Pi. A PLC-beta pulse in l05_bdkrb2 that
consumes surface PI(4,5)P2 now also slows TRPM4 recovery, so the lipid and
the cation route are coupled in both directions through that pool. K also
permeates; it is carried on the same l10_nak potassium pools using the
TRPM5 permeability and voltage bias, since TRPM4 selects monovalents
without discriminating strongly between Na and K.

Assumed: a 1 U illustrative surface cohort, unlike the empty TRPM5 cohort,
because TRPM4 is broadly expressed while TRPM5 is restricted. No copy number
is measured here, and the amount is an arbitrary scale, not a prediction.
Channel replacement is out of scope for one stimulus, as in l08_trpm5, so
there is no synthesis or retirement and the cohort is conserved. No membrane
potential is computed; the fixed exp(-F Vm/RT) bias of l08_trpm5 is reused,
which also leaves out the strong voltage dependence Launay et al. report.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l10_nak import potassium_in, potassium_out, sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LipidDependentCation(Component):
    source = (
        "PMID 12015988 for Ca activation, monovalent selectivity, Ca "
        "impermeability and desensitization; 0.4 U half-activation from the "
        "reported ~0.4 uM whole-cell value at 1 uM/U. Nilius et al., EMBO J "
        "(2006) for PI(4,5)P2-dependent resensitization, entered as a "
        "0.5 U half-maximal lipid term on recovery only. Assume gating up to "
        "4/T and desensitization up to 1/T, with recovery at a tenth of "
        "that, matching the l08_trpm5 state scale so the two routes are "
        "comparable. Reuse its 0.2/(U T) permeability, equal effective "
        "volumes and fixed exp(-F Vm/RT) = 2. Rate forms are assumed."
    )
    ready: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    desensitized: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    fast = parameter(4 / T, nonnegative=True)
    slow = parameter(1 / T, nonnegative=True)
    bias = parameter(2, within=(0.001, 100))
    permeability = parameter(0.2 / (U * T), nonnegative=True)
    half = parameter(0.4 * U, within=(0.001, 1000))
    lipid_half = parameter(0.5 * U, within=(0.001, 1000))
    _drive = ca / (half + ca)
    _conductance = permeability * opened
    _lipid = lipid / (lipid_half + lipid)
    budget = share(opened, capacity=(fast + slow) * opened, grant=proportional)
    activate = flow(source=ready, target=opened, rate=fast * ready * _drive)
    close = flow(source=opened, target=ready, rate=fast * opened * half / (half + ca))
    # Sustained internal Ca drives the channel into the desensitized state;
    # only bound PI(4,5)P2 brings it back, so lipid loss is an exit from the
    # conducting cohort without any change in total channel.
    adapt = flow(source=opened, target=desensitized, rate=slow * opened * ca / (1 * U + ca))
    recover = flow(source=desensitized, target=ready, rate=0.1 * slow * desensitized * _lipid)
    enter_na = flow(source=no, target=ni, rate=_conductance * downhill.of(bias * no, ni),
                    publish_total=True)
    leave_na = flow(source=ni, target=no, rate=_conductance * downhill.of(ni, bias * no),
                    publish_total=True)
    enter_k = flow(source=ko, target=ki, rate=_conductance * downhill.of(bias * ko, ki),
                   publish_total=True)
    leave_k = flow(source=ki, target=ko, rate=_conductance * downhill.of(ki, bias * ko),
                   publish_total=True)


ready, opened, desensitized = (
    cell.stock(cytosol, "trpm4_" + state, U)
    for state in ("ready", "open", "desensitized")
)
route = LipidDependentCation(
    ready=ready, opened=opened, desensitized=desensitized, ca=calcium, lipid=pip2,
    ni=sodium_in, no=sodium_out, ki=potassium_in, ko=potassium_out,
).named("l08b_trpm4_gating")
# `ready` is drawn only by `activate` and `desensitized` only by `recover`,
# so neither needs a policy; `opened` has two exits and carries `budget`.
# The ion pools keep the single policies declared with them in l10_nak.
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {ready: 1 * U, opened: 0 * U, desensitized: 0 * U}

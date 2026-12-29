"""SCF-beta-TrCP captures the thirteen-site GLI3 degron and tags four lysines.

Reactome R-HSA-5610746 (release 99, Reaction, ciliary base):
p13S-GLI3:SUFU + Ub -> 4xUb-p13S-GLI3:SUFU, catalysed by
BTRC:CUL1:RBX1:SKP1. PMID 16371461 (transfected cells, site mutants):
hyperphosphorylated GLI3 binds beta-TrCP directly through at least
three motifs and is polyubiquitinated at Lys773, Lys778, Lys784 and
Lys800. PMID 16705181 shows the PKA and GSK3 sites are needed for
SCF-beta-TrCP ubiquitination. No rate constant is given by them.

Reuse the active SCF-BTRC of l09_btrc, which PER1, beta-catenin and
GLI1 also draw on, and the precharged packages those routes use. The
client is the complete degron of l09_gsk3_gli3, so the ligase cannot
act before PKA, CK1 alpha and GSK3B have. Reuse competes with
commitment: escape returns ligase and degron intact. At transfer the
ligase is released. SUFU stays on the tagged chain, as in the event,
until proteasomal processing to the repressor (R-HSA-5610754), which
is not built here.

Compare, at equal degron, PER1 and beta-catenin tagging and the
package draw as the GLI3 input varies. Implemented without execution.
Illustrative, not a prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_btrc import active as ligase
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_gsk3_gli3 import degron
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DegronCapture(Component):
    source = (
        "R-HSA-5610746, PMID 16371461. Borrow the PER1 values of "
        "l09_btrc: encounter 1/(U T), escape 0.5/T and transfer "
        "1/(U T) at unit package. Count one precharged package per "
        "tagged lysine, four per GLI3, with the first transfer "
        "limiting and chain length pooled in each package. Assumed "
        "and replaceable. One ligase per bound client, protected "
        "from its free loss."
    )
    ligase: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * ligase * client,
                 per_cycle=[move(1, client, bound), spend(1, ligase)])
    detach = cycle(rate=release * bound,
                   per_cycle=[move(1, bound, client), form(1, ligase)])
    tag = cycle(rate=transfer * bound * package,
                per_cycle=[move(1, bound, tagged), spend(4, package), form(1, ligase)],
                publish_extent=True)


bound, tagged = states = tuple(cell.stock(cytosol, name, U) for name in (
    "scf_btrc_sufu_gli3_p13", "ub4_sufu_gli3_p13",
))
parts: tuple[Component, ...] = (
    DegronCapture(ligase=ligase, client=degron, bound=bound, package=donor,
                  tagged=tagged).named("l09b_btrc_gli3"),
)
# Bound counts one GLI3, one SUFU, thirteen phosphates and one SCF-BTRC.
# Tagged drops the ligase and adds four packages. Add both to the GLI3
# and SUFU balances. Active SCF-BTRC and packages keep the policies
# already published for them.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

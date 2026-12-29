"""UPB-Q6P582-Q9BSJ2. MZT2A is the module on the GCP2 N-terminal
extensions that CM1 binding depends on. Its pool is declared here.

PMID 39321809 (Serna et al. 2024, Dev Cell; cryo-EM of human
gamma-TuRC with CDK5RAP2 CM1 and interface mutants): CM1 binds five
sites around the outside of the gamma-TuRC cone, and that binding
crucially depends on regulatory modules formed by MZT2 and the
N-terminal extensions of GCP2 (TUBGCP2). CM1 binding then promotes
lateral contacts between GCP subunits, brings the ring toward
microtubule-like conformations and releases the luminal actin that is
integral to the non-activated ring, raising nucleation.

Scope, after an overlap: this file first carried that activation step
as well, formed from the CM1-bound ring of l12_lrrk1 with its own
activated state, actin release and raised nucleation. Slot 02-b landed
l02b_turc_cm1_activation from the same paper, which owns exactly that:
the cm1_activated_gamma_ring, the released luminal actin counter and
the 2.5 nucleation gain. Two activated-ring routes drawing on one
CM1-bound pool would count the same published step twice, so the
activation, the actin release and the nucleation are dropped here and
left with that module. What remains is the part it does not have: the
MZT2A pool itself, with its supply and loss, so the subunit the
activation depends on is a counted quantity in this cell.

GCP2 is counted inside every ring rather than as a free pool, since it
is a core subunit, so MZT2A is the limiting partner of the pair.

Left undone, deliberately: wiring this pool into the activation rate,
which is where the dependence belongs. l02b_turc_cm1_activation owns
that rate, and with MZT2A at the zero default a strict requirement
would switch off a route that module has already landed and written
its comparison around. That is a change for its author to make
together with a non-zero MZT2A supply, not one to force from here.
Until then the dependence is recorded in this docstring and in the
pool, not in a rate: the amount of MZT2A is tracked, and nothing in
the cell yet reads it.
"""
from cellmodel import Quantity, Stock, T, U
from cellmodel import Component
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


module = cell.stock(cytosol, "free_mzt2a", U)
parts: tuple[Component, ...] = (
    Access(pool=module).named("l02_free_mzt2a_access"),
    synthesis(module, 0 * U / T, source="Conditional free MZT2A supply. Assumed."),
    degradation(module, 0.1 / T, source="Borrow the free NME7 lifetime of 10 T."),
)
# Hepatocyte TUBGCP2 3.85e4 copies per cell (PMID 35579278, EV2 Tab3
# row 8578) is a whole-cell total and sets no U for either subunit here.
start: dict[Stock, Quantity] = {module: 0 * U}

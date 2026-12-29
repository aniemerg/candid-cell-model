"""UPB-Q6P582-Q9BSJ2. The MZT2:GCP2 module state is what lets CM1
activate the gamma-TuRC, and tubulin is the substrate that responds.

PMID 39321809 (Serna et al. 2024, Dev Cell; cryo-EM of human
gamma-TuRC with CDK5RAP2 CM1 and mutants): CM1 binds five sites
around the outside of the gamma-TuRC cone, and that binding
crucially depends on regulatory modules formed by MZT2 and the
N-terminal extensions of GCP2 (TUBGCP2) subunits. CM1 binding
promotes lateral interactions between GCP subunits, which brings the
ring toward microtubule-like conformations and releases the luminal
actin that is integral to the non-activated ring, boosting
nucleation activity.

Coded here: the CM1-engaged ring of l12_lrrk1, phospho-CDK5RAP2 on a
gamma ring, takes one free MZT2A into the regulatory module state and
releases its luminal actin monomer into the shared ACTB pool. Only
that state nucleates at the raised rate, using the per-gamma capture
coefficient of l05_brsk1 and the fourteen gamma per ring of l01_nme7,
so soluble tubulin dimers of l06_ift74 are the responding substrate
and free MZT2A supply limits how much ring can be activated. A ring
in the module state is out of the basal growth and NME7 routes that
read the CM1-bound pool, so the two are not double counted.

GCP2 is counted inside the ring rather than as a free pool, since it
is a core subunit of every gamma-TuRC here, so MZT2A is the limiting
partner. One module per ring stands for the five CM1 sites and the
several GCP2 extensions, whose number this cell does not resolve.
Assumed: 1/(U T) encounter and 2 T residence, a twofold nucleation
gain for 'boosts activity', which the paper does not quantify, one
luminal actin per ring, and its recapture when the module leaves,
which was not shown. Hepatocyte TUBGCP2 3.85e4 copies per cell (PMID
35579278, EV2 Tab3 row 8578) is a whole-cell total and sets no U.
MZT2A starts at zero, so nothing changes without it.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions.l05_brsk1 import capture
from runs.contributions.l06_ift74 import polymer, soluble
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_lrrk1 import bound
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ModuleActivation(Component):
    source = (
        "PMID 39321809. Assume one MZT2A module per CM1-engaged ring, "
        "1/(U T) encounter and 2 T residence as l12_lrrk1 and l01_nme7 "
        "assume for ring contacts, and a twofold nucleation gain over "
        "the gain of 1 that module gives the CM1-bound ring on the same "
        "l05_brsk1 per-gamma coefficient and 14 gamma per ring. The "
        "boost is unquantified in the paper. One luminal actin leaves "
        "on activation and is taken back if the module departs, which "
        "was not shown and keeps actin counted."
    )
    ring: Stock = reads_amount(U)
    module: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    gain = parameter(2, nonnegative=True)
    engage = cycle(rate=association * ring * module,
                   per_cycle=[move(1, ring, activated), spend(1, module), form(1, actin)],
                   publish_extent=True)
    depart = cycle(rate=off * activated,
                   per_cycle=[move(1, activated, ring), form(1, module), spend(1, actin)])
    nucleate = flow(source=dimers, target=lattice,
                    rate=capture.gain * 14 * activated * gain * dimers, publish_total=True)


module, activated = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_mzt2a", "phospho_cdk5rap2_gamma_ring_mzt2a",
))
parts: tuple[Component, ...] = (
    Access(pool=module).named("l02_free_mzt2a_access"),
    Access(pool=activated).named("l02_mzt2a_module_ring_access"),
    ModuleActivation(ring=bound, module=module, activated=activated, actin=actb_protein,
                     dimers=soluble, lattice=polymer).named("l02_mzt2a_gcp2_activation"),
    synthesis(module, 0 * U / T, source="Conditional free MZT2A supply. Assumed."),
    degradation(module, 0.1 / T, source="Borrow the free NME7 lifetime of 10 T."),
)
# The activated ring counts one scaffold, its phosphate, fourteen gamma
# equivalents and one MZT2A, and holds no luminal actin. Vary MZT2A at
# matched rings and compare polymer with the basal CM1 route.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

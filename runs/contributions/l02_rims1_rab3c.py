"""OPR-Q86UR5-Q96E17. RIM1 binds GTP-loaded RAB3C, the effector arm
the dense-core route needs beside rabphilin.

PMID 31679900 (Persoon et al. 2019, Neuron; neurons with RAB3 and RIM
loss) is the step behind the edge: the RAB3-RIM pathway is essential
for the release of neuromodulators, that is for dense-core vesicle
secretion, so RIM is the effector through which loaded RAB3 acts.

l11_rab3c cycles RAB3C through its GEF and GAP, docks dense-core
vesicles and lets rabphilin-3A occupy the loaded switch, protecting
it from the GAP. Coded here is the second effector: one RIM1 binds
one GTP-loaded RAB3C and lets go again, with the capture and release
that module borrows for rabphilin. RIM1 is new to this cell and is
declared here with its own supply and loss, so other components can
import it.

What changes downstream of RAB3C: the loaded switch is shared, so
RIM1 and rabphilin-3A compete for it, and a switch held by RIM1 is
not held by rabphilin. The loaded pool is also what the docking step
spends, so RIM1 lowers docking at a fixed GEF supply; the pool keeps
its allocation with the Rab3 cohorts l11_rab3b set up.

Deliberately not coded: the release step itself. This cell takes
dense-core vesicles only as far as docking, with no fusion or
neuropeptide output, so the paper's requirement cannot be expressed
as a released cargo and the RIM1 complex is counted rather than made
to license anything. Saying otherwise would overstate the model. The
protection from the GAP that rabphilin is given is not extended to
RIM1, since no such measurement exists for it; that absence, not a
claim of equality, is why the two effectors differ here. Assumed:
one RIM1 per switch and the borrowed rates. RIM1 is absent by
default, so l11_rab3c behaves as before without it.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_rab3c import loaded
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EffectorResidence(Component):
    source = (
        "PMID 31679900 for the RAB3-RIM pathway; the binding itself is "
        "long established for Rab3 effectors. Assume one RIM1 per "
        "GTP-loaded RAB3C with the l11_rab3a capture of 1/(U T) and "
        "release of 0.5/T that rabphilin uses, and no protection from "
        "the GAP, which was measured for rabphilin only."
    )
    loaded: Stock = reads_amount(U)
    effector: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * loaded * effector,
                 per_cycle=[move(1, loaded, held), spend(1, effector)], publish_extent=True)
    leave = cycle(rate=release * held,
                  per_cycle=[move(1, held, loaded), form(1, effector)])


rims1 = cell.stock(cytosol, "available_rims1", U)
held = cell.stock(cytosol, "dense_core_rab3c_gtp_rims1", U)
parts: tuple[Component, ...] = (
    Access(pool=rims1).named("l02_available_rims1_access"),
    Access(pool=held).named("l02_rab3c_rims1_access"),
    EffectorResidence(loaded=loaded, effector=rims1, held=held).named("l02_rims1_rab3c_residence"),
    synthesis(rims1, 0 * U / T, source="Conditional presynaptic RIM1 cohort. Assumed."),
    degradation(rims1, 0.05 / T, source="Assume a 20 T free lifetime. Not measured."),
)
# Held counts one RAB3C with its GTP, one dense-core vesicle and one
# RIM1. Vary RIM1 at matched rabphilin and compare the two effector
# complexes and docked vesicles.
start: dict[Stock, Quantity] = {rims1: 0 * U, held: 0 * U}

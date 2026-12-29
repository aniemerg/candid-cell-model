"""Q8NFH8 REPS2 (POB1) and Q9UBC2 EPS15L1 (Eps15R). Vary free REPS2
and compare the Eps15R left mobile for FCHO1 pit priming and AP2
delivery to EPN3 coats (l01_eps15l1), and the REPS2 left for its
epsin-1 contact and insulin receptor entry (l06_reps2_uptake) and for
RalBP1 (l12b_reps2_rala).

PMID 10393179 (Nakashima 1999, EMBO J; A431 and CHO-IR cells) shows
the POB1 EH domain binding epsin and Eps15 directly, and POB1 mutants
blocking EGF and insulin internalization while transferrin uptake is
unaffected. l06_reps2_uptake took the epsin-1 branch of that result.
The entry pairs REPS2 with the Eps15 paralog Eps15R, which this cell
models separately.

Demonstrated: EH-domain binding of Eps15 itself. Extrapolated to the
paralog, and said plainly: the paper did not test Eps15R, which shares
the NPF motifs an EH domain reads. The rates are the EH-domain values
of l06_reps2_uptake unchanged, so epsin-1 and Eps15R compete for free
REPS2 on equal terms and the split follows their amounts.

The consequence here is availability on both sides. A REPS2-held
Eps15R is not in the mobile pool that binds FCHO1, so more REPS2 gives
less primed pit and less AP2 handed to coats; and a REPS2 holding
Eps15R is not holding epsin-1, so the insulin receptor entry route of
l06_reps2_uptake falls as Eps15R rises. Nothing is said about Eps15R
in the nucleus, which keeps its own exchange, or about a REPS2 role in
the pit itself, which is not shown. Empty by default.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_eps15l1 import mobile
from runs.contributions.l06_reps2_uptake import EhEpsinCapture
from runs.contributions.l12_reps2 import reps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EhParalogCapture(EhEpsinCapture):
    source = (
        "PMID 10393179 EH-domain binding of Eps15, carried to the "
        "paralog Eps15R as a family-level extrapolation. The "
        "l06_reps2_uptake values unchanged: 1/(U T) capture and 2 T "
        "residence, both assumed, with no affinity measured for "
        "either partner."
    )


# Owned here: the REPS2:Eps15R pair. Free REPS2 keeps its owner and its
# policy (available_reps2_access in l12_reps2), under which this
# capture competes with the epsin-1 and RalBP1 contacts. Mobile Eps15R
# keeps its owner, l01_eps15l1; it gained a second consumer here, so
# its one policy was added there. The pair has one route out, release.
pair = cell.stock(cytosol, "reps2_eps15l1", U)
parts: tuple[Component, ...] = (
    EhParalogCapture(receptor=reps, sites=mobile, occupied=pair).named("l01_reps2_eps15l1_capture"),
)
start: dict[Stock, Quantity] = {pair: 0 * U}

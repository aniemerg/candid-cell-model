"""Q8IVT2 MISP and Q14203 DCTN1 (p150Glued). The state that matters is
MISP holding dynactin at the cortex: it takes dynactin out of the free
pool, so the routes whose activity falls are the ones that load it,
above all kinetochore corona loading and the BICD2 handoff of
l01_knl and l11_dynactin, and the substrate that responds is the
dynactin-dependent capture there.

PMID 23874158 and PMID 24867236 (human cells, mitosis) report MISP
binding the dynactin subunit p150Glued and localizing dynein-dynactin
at the cell cortex, where it is needed for proper spindle orientation;
PMID 17828275 is the earlier MISP characterization. Demonstrated: the
p150Glued contact and cortical localization of dynactin by MISP.
Assumed: 1:1 binding, both rates, and that the hold is reversible with
dynactin returned.

Limited case. The cell keeps one MISP pool, the brush-border rootlet
pool of l12_misp, and one dynactin pool. This file reads that MISP as
the cortical protein, so an illustrative run should treat the rootlet
comparison and this cortical one as separate scenarios rather than
reading both at once from one supply. Splitting MISP into interphase
and mitotic pools is the better fix and belongs with its owner. What
is not modeled: spindle orientation itself, pulling force, and the
PLK1 phosphorylation that times MISP at the cortex. Those are
unknowns and not zeros.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_misp import unit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalAnchor(SkaPairing):
    source = (
        "PMID 23874158 and 24867236 give the contact and the "
        "localization, no affinity. Assumed 1/(U T) encounter and "
        "2 T residence, the l01_ska2 scale, which matches the 1/(U T) "
        "dynactin capture of l01_knl, so cortical holding and corona "
        "loading start even at unit inputs."
    )


# Owned here: the cortical MISP:dynactin state. Free MISP keeps its
# owner and its policy (rootlet_misp_access in l12_misp). Free dynactin
# keeps its owner and its existing policy (the access share of
# CoronaLoading in l01_knl, bound to that stock), under which this hold
# competes with corona loading, BICD2 assembly and the other adaptors.
# The held state has one route out, release.
held = cell.stock(cytosol, "cortex_misp_dynactin", U)
parts: tuple[Component, ...] = (
    CorticalAnchor(first=unit, second=dynactin, pair=held).named("l01_misp_holds_dynactin"),
)
start: dict[Stock, Quantity] = {held: 0 * U}

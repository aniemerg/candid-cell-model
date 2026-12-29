"""Q9HB96 FANCE. The bridging subunit that makes a FANCL core complex
competent toward FANCI-FANCD2.

UniProt Q9HB96 with its references PMID 12093742, 12649160 and
17296736 (patient cells, binding assays and a structure of the
C-terminal domain): FANCE is required for nuclear accumulation of
FANCC and bridges the FA complex to FANCD2, which it binds directly.
Cells without FANCE do not monoubiquitinate FANCD2.

l09_ube2t counts only competent FANCL complexes and supplies them
ready-made. This file resolves FANCE in front of that stock. A core
without its FANCE bridge takes one free nuclear FANCE and becomes one
competent complex. So a finite FANCE supply limits competent ligase,
FANCI-FANCD2 marking by charged UBE2T and the ubiquitin drawn from
the shared nuclear donor. At matched bridge-less core and UBE2T vary
FANCE input and compare those.

Assumed: 1/(U T) joining, no release, 10 T free lifetimes as for the
competent complex. FANCC enters the nucleus with FANCE. Its
cytoplasmic pool has no stock, so that step is folded into the FANCE
supply. A bridge-less core has no activity here, which matches the
loss of marking without FANCE. Both inputs are zero by default, so
the ready-made supply of l09_ube2t is unchanged. For the split-input
comparison set that supply to zero, since the two are alternative
sources of the same complex.
Illustrative, not a prediction. Implemented and parse-checked only.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2t import ligase
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BridgeCompletion(Component):
    source = (
        "UniProt Q9HB96 references. One FANCE per core complex is "
        "assumed. Joining borrowed at the 1/(U T) scale this cell "
        "uses for final assembly steps, irreversible over the pulse."
    )
    core: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=joining * core * bridge,
                     per_cycle=[spend(1, core), spend(1, bridge), form(1, competent)],
                     publish_extent=True)


# Owned here: free nuclear FANCE and the bridge-less core. The competent
# complex keeps its owner (l09_ube2t), its supply and its loss.
fance = cell.stock(nucleus, "nuclear_free_fance", U)
core = cell.stock(nucleus, "fancl_core_without_fance", U)
parts: tuple[Component, ...] = (
    BridgeCompletion(core=core, bridge=fance, competent=ligase).named("l06_fance_bridge_completion"),
    # Joining and first-order loss draw on each free input.
    Access(pool=fance).named("l06_nuclear_free_fance_access"),
    Access(pool=core).named("l06_fancl_core_without_fance_access"),
    synthesis(fance, 0 * U / T, source="Optional FANCE input for the split comparison. No Translation exists."),
    synthesis(core, 0 * U / T, source="Optional bridge-less core input for the split comparison."),
    degradation(fance, 0.1 / T, source="Borrow the 10 T lifetime of the competent complex."),
    degradation(core, 0.1 / T, source="Borrow the 10 T lifetime of the competent complex."),
)
start: dict[Stock, Quantity] = {fance: 0 * U, core: 0 * U}

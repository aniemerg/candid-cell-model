"""Q8TF30, PMIDs 18614018, 23027905 and 26823012. Active
Rab1 recruits WHAMM to tubules and limits its actin nucleation.
Interpret the existing HOOK2 peripheral tracer as bearing active
Rab1A. Follow the microtubule-binding interval only, assuming
release before HOOK2 motor recruitment. At matched dynein and
cargo compare perinuclear arrival and BICD2 access. Count one
tubule and WHAMM per recruited or tethered state and one lattice
equivalent in tethered. No de novo membrane or actin assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_hook2 import cargo
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WhammContact(BAF45Binding):
    source = (
        "Assume sequential capture with the HOOK2 unit encounter "
        "scale 1/(U T), 2 T residence at each contact and reverse "
        "order release. Temporary exclusion from motor capture is "
        "a spatial hypothesis, not a shared binding epitope."
    )


free, recruited, tethered = states = tuple(
    cell.stock(cytosol, name, U) for name in
    ("free_whamm", "rab1a_tubule_whamm", "rab1a_tubule_whamm_lattice")
)
parts: tuple[Component, ...] = (
    WhammContact(scaffold=cargo, partner=free, assembled=recruited).named("whamm_tubule"),
    WhammContact(scaffold=recruited, partner=polymer, assembled=tethered).named("whamm_lattice"),
    Access(pool=cargo).named("rab1a_tubule_access"),
    Access(pool=free).named("whamm_access"),
    Access(pool=recruited).named("tubule_whamm_access"),
    synthesis(free, 0 * U / T, source="Optional WHAMM supply with the early secretory tracer."),
    degradation(free, 0.05 / T, source="Borrow 20 T free HOOK2 adaptor lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

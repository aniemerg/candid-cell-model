"""P49683. PMID 28154160 Fig 1, tagged PRLHR localization in
ciliated human RPE cells depends on TULP3. Compare generic GPCR
entry with a separate PRLHR pulse at fixed IFT-A core and TULP3.
Exclude PRLHR from the generic input. Loaded holds one of each
until entry. No inferred ciliary G protein coupling or exit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l11_tulp3 import TulpRecruitment, CiliaryDelivery, free, core, localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrlhrCapture(TulpRecruitment):
    source = (
        "Assume permissive lipid context and generic GPCR recruitment "
        "1/(U^2 T). Localization dependence need not imply direct binding."
    )


surface = cell.stock(cytosol, "surface_prlhr", U)
loaded = cell.stock(cytosol, "prlhr_tulp3_ift_a", U)
inside = cell.stock(cilium, "delivered_prlhr", U)
parts: tuple[Component, ...] = (
    PrlhrCapture(adaptor=free, core=core, receptor=surface, loaded=loaded),
    CiliaryDelivery(peripheral=localized, adaptor=free, core=core,
                    loaded=loaded, inside=inside).named("prlhr_entry"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (surface, loaded, inside)}

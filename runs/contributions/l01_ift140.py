"""PMC10011728, TULP3-dependent ARL13B ciliary localization in
mammalian cells. Vary IFT140 during l08_ifta assembly at matched
TULP3, SSTR3 and INPP5E. Compare SSTR3 arrival and INPP5E retention.
Count one ARL13B across periciliary, loaded, anchor and tethered forms.
Only loaded holds one TULP3 and one core, including its IFT140.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_arl13b import anchor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_tulp3 import TulpRecruitment, CiliaryDelivery, free, core, localized
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Arl13bCapture(TulpRecruitment):
    source = (
        "PMC10011728. Assume mature membrane ARL13B loads on the same "
        "TULP3 and IFT-A sites as GPCR cargo. Borrow 1 T loading at "
        "unit inputs without imposing a separate lipid requirement."
    )


class Arl13bArrival(CiliaryDelivery):
    source = (
        "Borrow 2 T basal passage and 1 T at unit peripheral IFT-A. "
        "Assume immediate carrier return and membrane retention on entry."
    )


surface = cell.stock(cytosol, "periciliary_arl13b", U)
loaded = cell.stock(cytosol, "tulp3_ifta_arl13b", U)
parts: tuple[Component, ...] = (
    Arl13bCapture(adaptor=free, core=core, receptor=surface, loaded=loaded),
    Arl13bArrival(peripheral=localized, adaptor=free, core=core, loaded=loaded, inside=anchor),
    # One policy for periciliary ARL13B. l12_ift46_arl13b also draws on it.
    Access(pool=surface).named("periciliary_arl13b_access"),
)
start: dict[Stock, Quantity] = {surface: 0 * U, loaded: 0 * U}

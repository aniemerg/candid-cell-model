"""PMC6295892 reports a 1:1 full-length human MICAL1:Rab8
complex and activation in vitro, apparent Kd around 8 micromolar.
Select the membrane-accessible GTP cohort. Omit weaker GDP effects
without assuming no binding. Require release before GAP action.

At equal Rabin8 input compare PKD2 delivery and Arp2/3 substrate
across MICAL1 amounts. Count one GTP-loaded RAB8A and one MICAL1
per complex alongside the Plexin-bound enzyme. One representative
ACTB oxidation transfers a unit from polymer to modified ACTB.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_sema3b import free, ActinOxidation, filament, oxidized, nadph, nadp
from runs.contributions.l08_rabin8 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RabActivation(SkaPairing):
    source = (
        "Borrow Plexin recruitment 1/(U T) and 1/T release. "
        "U has no molar mapping. Assume the recruited enzyme "
        "has the same ACTB turnover as Plexin-activated MICAL1."
    )


bound = cell.stock(cytosol, "rab8a_gtp_mical1", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("free_mical1_access"),
    RabActivation(first=active, second=free, pair=bound, off=1 / T),
    ActinOxidation(enzyme=bound, polymer=filament, modified=oxidized,
                   donor=nadph, spent=nadp).named("rab8_mical1_oxidation"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

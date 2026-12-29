"""Compare dimer return and IFT74 loading with matched ninein sites.

The retained state holds one CCDC61 and a complete preexisting
CCDC120:CEP170:ninein anchor with its terminal polymer unit. Do
not draw another dimer or assign one copy per entire appendage.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc120 import anchored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnchorRetention(SkaPairing):
    source = (
        "PMID 31789463 human CCDC61:CEP170 interaction at subdistal "
        "appendages and PMID 32375023 microtubule binding. Assume "
        "CCDC61 engages an existing end anchor and delays end loss "
        "until dissociation. Use 1/(U T) encounter as for CCDC120 "
        "and an assumed 2 T dwell, half the basal end residence."
    )


free = cell.stock(cytosol, "available_ccdc61", U)
retained = cell.stock(cytosol, "ccdc61_ccdc120_cep170_nin_end", U)
parts: tuple[Component, ...] = (
    Access(pool=anchored).named("ccdc120_anchored_access"),
    AnchorRetention(first=anchored, second=free, pair=retained),
)
start: dict[Stock, Quantity] = {free: 0 * U, retained: 0 * U}

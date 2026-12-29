"""Compare KRIT1 retention and branch recruitment at matched ATAT1.

Count one linker and one acetylated lattice dimer in both states.
Only the bridge holds an ACTB polymer unit. Both leave the shared
free inventories until ordered release. Neither polymer is created.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_atat1 import marked
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GasLink(SkaPairing):
    source = (
        "Q86XJ1 PMID 21561867, G2L3 association with microtubules and "
        "F-actin via distinct domains and increased localization on "
        "acetylation. Model the acetylation-enriched cohort only, "
        "without direct K40 recognition. Assume lattice first and one "
        "contact per polymer, 1/(U T) capture and 0.5/T escape."
    )


free, docked, bridge = states = tuple(cell.stock(cytosol, key, U) for key in
    ("available_gas2l3", "gas2l3_k40ac", "gas2l3_k40ac_actb"))
parts: tuple[Component, ...] = (
    GasLink(first=free, second=marked, pair=docked).named("gas2l3_lattice"),
    GasLink(first=docked, second=filament, pair=bridge).named("gas2l3_actin"),
    Access(pool=docked).named("gas2l3_docked_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

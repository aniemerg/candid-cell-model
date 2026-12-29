"""Compare OSBP countertransport and ACTB available to Arp2/3 as
Golgi PI4P rises. Each membrane state holds one phosphoinositide
and one GOLPH3. Both late states retain a MYO18A contact, only
the bridge holds a polymer unit. Dissociation restores all pools.
No assignment of an ATP-driven power stroke or budding rate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_osbp import pip
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GolgiLink(SkaPairing):
    source = (
        "Q9H4A6 PMID 19837035 lipid binding and MYO18A-mediated link "
        "to F-actin. Assume sequential assembly with unit contacts, "
        "1/(U T) association and 0.5/T release. Hepatocyte total "
        "copies do not establish available Golgi fractions."
    )


free, docked, linker, loaded, bridge = states = tuple(cell.stock(cytosol, key, U) for key in
    ("available_golph3", "pi4p_golph3", "available_myo18a", "pi4p_golph3_myo18a", "pi4p_golph3_myo18a_actb"))
parts: tuple[Component, ...] = (
    GolgiLink(first=free, second=pip, pair=docked).named("golph3_lipid"),
    GolgiLink(first=docked, second=linker, pair=loaded).named("golph3_linker"),
    GolgiLink(first=loaded, second=filament, pair=bridge).named("golph3_bridge"),
    Access(pool=docked).named("golph3_docked_access"),
    Access(pool=loaded).named("golph3_loaded_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

"""Compare CUL7-dependent LL5beta disposal and terminal reversal.

A membrane LL5beta holding CLASP2 leaves the OBSL1 client pool
until release. Both docking and protected states retain one of each.
Only protected holds two dimers, as in l01_clasp2. Return the docked
unit after maturation. No additional LL5beta supply or lumped loss.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_clasp2 import InterfaceProtection, free
from runs.contributions.l01_obsl1 import client
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l08_kank1 import tethered
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tuba1b import interface, tip, sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Ll5Dock(SkaPairing):
    source = (
        "PMID 16824950 HeLa cortex and migrating fibroblasts. Assume "
        "one CLASP2 per membrane PHLDB2 with ELKS permissive. Borrow "
        "KANK 1 T encounter at unit input and 2 T residence. Treat "
        "exclusion of 3M recognition during docking as a hypothesis."
    )


class Ll5Retention(InterfaceProtection):
    source = (
        "Transfer KANK-dependent CLASP2 capture and maturation to the "
        "docked complex, 1/(U T) association, 0.5/T escape. Reuse "
        "after each capture is possible before LL5beta dissociation."
    )


docked = cell.stock(cytosol, "phldb2_clasp2", U)
protected = cell.stock(cytosol, "phldb2_clasp2_terminal_pair", U)
parts: tuple[Component, ...] = (
    Ll5Dock(first=client, second=free, pair=docked),
    Access(pool=client).named("membrane_ll5_access"),
    Access(pool=free).named("free_clasp2_access"),
    Access(pool=docked).named("ll5_clasp2_access"),
    Ll5Retention(cortex=tethered, free=docked, exposed=interface, protected=protected,
                 terminal=tip, mature=sites, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {docked: 0 * U, protected: 0 * U}

"""THSD1 partitions talin and recruitable FAK at nascent adhesions.

Q9NS62, PMID 29069646 reports THSD1 association with talin and
enhanced FAK–talin interaction. Select the accessible surface
fraction. Assume talin capture first, followed by a FAK-containing
unit from the existing recruitable FAK/Src cohort. Represent only
its recruitment phase, excluding concurrent MET engagement.
No direct collagen receptor role or catalytic gain assigned.

At matched talin and MET compare integrin loading and MET-linked
paxillin phosphorylation across THSD1 inputs. Count one THSD1 and
one talin in each complex and a FAK/Src unit only in the second.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_krit1 import talin
from runs.contributions.l12_met_pxn import enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NascentAssembly(TransContact):
    source = (
        "Assume reversible unit encounters 1/(U T) and 2 T residence "
        "per contact. Release kinase before talin becomes available."
    )


surface, bound, assembled = (cell.stock(cytosol, label, U) for label in (
    "surface_thsd1", "thsd1_talin", "thsd1_talin_fak_src",
))
parts: tuple[Component, ...] = (
    Access(pool=bound).named("thsd1_talin_access"),
    NascentAssembly(receptor=surface, sites=talin, occupied=bound).named("thsd1_talin_capture"),
    NascentAssembly(receptor=bound, sites=enzyme, occupied=assembled).named("thsd1_fak_capture"),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U, assembled: 0 * U}

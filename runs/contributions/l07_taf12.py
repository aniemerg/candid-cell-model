"""TAF12 chooses between TAF4 in TFIID and TADA1 in SAGA.

Q16514 doi:10.1038/s41594-021-00682-7, human SAGA core structure.
Count one TAF12-TADA1 pair per SAGA versus two TAF12-TAF4 pairs
per TFIID. Assume cytosolic pairing, import and placement before
SUPT7L-TAF10 commitment. This order is a model choice. The remaining
set includes the TAF6L partner module, excludes KAT2A, and supplies
neither of the two explicitly imported pairs.

Replace an equivalent prebuilt l07_supt7l remainder pulse. At fixed
TAF12 templates vary TADA1 templates. Compare TFIID commitment and,
with ATAC available, return of KAT2A to SAGA and H3K9 acetylation.
Count one TAF12 in the cytosolic pair, imported pair, remainder and
each subsequently completed SAGA complement. No extra writer input.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l04_taf11_13 import taf_supply
from runs.contributions.l04_taf12 import twelve
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_supt7l import SptImport, SptPair, remainder
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TadaPair(SptPair):
    source = "Match TAF4-TAF12 encounter 1/(U T) and 2 T dwell without assuming an affinity advantage."


class TadaImport(SptImport):
    source = "Borrow SUPT7L-TAF10 1 T transit and 1/(U T) partner capture, import carriers implicit."


tada, supply, initial = taf_supply("tada1")
pair = cell.stock(cytosol, "tada1_taf12", U)
imported = cell.stock(nucleus, "imported_tada1_taf12", U)
rest = cell.stock(nucleus, "saga_without_kat2a_tada1_taf12_supt7l_taf10", U)
parts: tuple[Component, ...] = (
    *supply,
    TadaPair(reader=tada, free=twelve, bound=pair),
    RemodelerAccess(pool=pair).named("tada1_taf12_access"),
    TadaImport(pair=pair, nuclear=imported, remainder=rest, complete=remainder),
)
start: dict[Stock, Quantity] = {**initial, pair: 0 * U, imported: 0 * U, rest: 0 * U}

"""Calcium-responsive S100A11 bridges across available annexin A2.

P31949. PMID 17144662 supports calcium-sensitive recognition of
the annexin A2 N terminus. Transfer two binding faces of an S100
dimer to adjacent accessible junctional annexins. Hypothesize that
occupied sites are spatially unavailable for PLEKHG4B. No change
to extracellular ANXA2 or preassembled S100A10 complexes.

At fixed calcium and annexin vary local S100A11. Compare junctional
GEF and CDC42 exchange. Count single and double once in sensor
balance and with weights one and two in annexin balance respectively.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_s100p import TailCapture
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_plekhg4b import annexin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AnnexinBridge(TailCapture):
    source = (
        "Sequential equivalent contacts at 1/(U T) with 2 T residence "
        "per step. Match junctional GEF buffered calcium midpoint 1 U. "
        "Ignore avidity and resolve the last bound site first on release."
    )


dimer = cell.stock(cytosol, "junctional_s100a11_dimer", U)
single = cell.stock(cytosol, "s100a11_one_anxa2", U)
double = cell.stock(cytosol, "s100a11_two_anxa2", U)
parts: tuple[Component, ...] = (
    Access(pool=annexin).named("junctional_anxa2_access"),
    Access(pool=single).named("single_anxa2_access"),
    AnnexinBridge(ca=calcium, dimer=dimer, site=annexin, bound=single).named("first_anxa2"),
    AnnexinBridge(ca=calcium, dimer=single, site=annexin, bound=double).named("second_anxa2"),
)
start: dict[Stock, Quantity] = {dimer: 0 * U, single: 0 * U, double: 0 * U}

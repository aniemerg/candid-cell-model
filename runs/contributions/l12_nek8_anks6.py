"""Vary available NEK8 at fixed ANKS6 and ARL3 delivery with the
preassembled INVS accessory input omitted. Compare proximal versus
mobile NPHP3. Count a NEK8 and ANKS6 allotment in free cluster,
patch-bound cluster and retained cargo. Only the latter holds NPHP3.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_nphp3_invs import cluster, cilium
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell


class InversinPartners(SkaPairing):
    source = (
        "PMID 25599650 ANKS6-NEK8 association and PMC7202064 human "
        "RPE1 INVS compartment assembly. Assume equal functional sets "
        "before patch recruitment, borrowing 1/(U T) association and "
        "2 T residence. Count ciliary structural capacity only. No "
        "NPHP3 phosphorylation or direct NEK8-NPHP3 contact assumed."
    )


nek8 = cell.stock(cilium, "available_nek8_sets", U)
anks6 = cell.stock(cilium, "available_anks6_sets", U)
parts: tuple[Component, ...] = (
    Access(pool=cluster).named("anks6_nek8_cluster_access"),
    InversinPartners(first=nek8, second=anks6, pair=cluster),
)
start: dict[Stock, Quantity] = {nek8: 0 * U, anks6: 0 * U}

"""Resolve proximal retention after UNC119B delivery of NPHP3.

Q7Z494. PMC7202064 Figs. 3–5, human RPE1 cells, supports INVS
recruitment of ANKS6–NEK8 and enrichment of NPHP3 at high local
complex density. Supply preassembled ANKS6–NEK8 in cluster equivalents
and one corresponding inversin patch. NEK8 contributes to assembly
here, without modeling phosphorylation or assigning complex copy
numbers from imaging.

Vary proximal scaffold at matched UNC119B and ARL3 and compare mobile
membrane NPHP3. Include retained NPHP3 with membrane and both carrier
pools in the cargo balance. Both scaffold states retain one cluster
and patch. No further carrier consumption or loss of myristoylation.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_unc119b import membrane
from runs.nuclear_inventory import cell


class ProximalCapture(TransContact):
    source = (
        "Assume reversible 1/(U T) local encounters and 2 T residence "
        "at each step. Count a single accessible cargo site per dense "
        "patch. NPHP3 must leave before the cluster dissociates."
    )


patch, cluster, local, retained = (cell.stock(cilium, label, U) for label in (
    "invs_patch", "anks6_nek8_cluster", "invs_anks6_nek8", "invs_anks6_nek8_nphp3",
))
parts: tuple[Component, ...] = (
    Access(pool=local).named("inversin_patch_access"),
    ProximalCapture(receptor=patch, sites=cluster, occupied=local).named("invs_assembly"),
    ProximalCapture(receptor=local, sites=membrane, occupied=retained).named("invs_retention"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (patch, cluster, local, retained)}

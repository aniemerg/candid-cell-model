"""R-HSA-373741 PMID 12230981. PMC5045292 supports a shared
interface for same-cell clustering and intercellular recognition.
PMC2863080 motivates MAGI1 stabilization of SDK2 in retinal
photoreceptors. Assume that captured contacts retain the local
tail on MAGI1 until scaffold release. Compare in a separate SDK2
scenario without assuming SDK1 coexpression or cross-recognition.

At matched ER supply vary available opposing SDK2. Compare free
MAGI1 and local clustering. Count two local molecules per cis pair,
one local and one external per trans contact and one MAGI1 per
retained contact. Follow the same shared secretory machinery.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_sdk1 import SidekickContact, magi
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PhotoreceptorContact(SidekickContact):
    source = "PMC2863080. Borrow SDK1 unit encounters and 2 T dimer and 1 T scaffold residence."


er, loaded, outbound, golgi, surface, opposite, cis, trans, held = states = tuple(
    cell.stock(cytosol, "sdk2_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "surface", "neighbor", "cis", "trans", "trans_magi1")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("sdk2_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("sdk2_delivery"),
    Access(pool=surface).named("sdk2_surface_access"),
    Access(pool=trans).named("sdk2_trans_access"),
    PhotoreceptorContact(local=surface, neighbor=opposite, cis=cis, trans=trans, scaffold=magi, held=held),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

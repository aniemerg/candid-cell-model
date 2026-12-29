"""R-HSA-9838620 AFG3L2:Zn2+ hexamer. Zinc as a limiting cofactor.

Reactome complex R-HSA-9838620 in R-HSA-9837999: AFG3L2 Q9Y4W6 with
Zn2+, inner membrane, protease sites in the matrix. PMID 30544562
(human AFG3L2 catalytic core, cryo-EM with substrate): each subunit
carries one zinc in its protease site. l03_afg3l2 builds the hexamer
from mature subunits and counts the metal as part of the subunit,
so zinc could never limit the protease.

Here the free homohexamer exchanges its six zinc with the matrix
exchangeable pool that ZnT9 exports in l03_slc30a9 and that MPP
shares in l03_mpp_zinc. The zinc-free hexamer is a separate stock
with no proteolysis. When matrix zinc is drained, reloading slows,
active hexamer falls, and its clients see less: MRPL32 maturation
and large subunit assembly in l03_afg3l2, and removal of orphan
MT-CO1 and MT-ATP6 in l03_afg3l2_capture. Loss of metal from the
site inside mitochondria is not measured. Chelator sensitivity of
this protease family supports reversibility in vitro only.

Hexamers holding a client keep their metal. New hexamers still
arrive loaded, which absorbs zinc entry into the matrix. The mixed
SPG7 particle is left loaded. All six sites are exchanged together,
a lumping of six independent sites. Unfolding by the ATPase ring
without proteolysis is not modeled.

Niu PMID 35579278 EV2 Tab3 row 10373: 7.09e5 AFG3L2 copies per
hepatocyte, one zinc each, not mapped to U. Mathieson PMID 29449567
Data 2 row 121 sets the hexamer loss in l03_afg3l2. The zinc-free
hexamer borrows it. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l03_afg3l2 as homo
from runs.contributions.l03_slc30a9 import inside as zinc
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class HexamerZincExchange(Component):
    source = (
        "Assumed, after l03_mpp_zinc. Zinc leaves a free loaded hexamer "
        "with a mean 1000 T and rebinds at 1/(U T), first order in "
        "zinc with the first site limiting. Six zinc per hexamer. In a "
        "closed matrix with 1 U hexamer about 1 percent rests zinc-free."
    )
    holo: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    off = parameter(0.001 / T, nonnegative=True)
    on = parameter(1 / (U * T), nonnegative=True)
    lose = cycle(rate=off * holo, per_cycle=[move(1, holo, apo), form(6, zinc)])
    reload = cycle(rate=on * apo * zinc,
                   per_cycle=[move(1, apo, holo), spend(6, zinc)], publish_extent=True)


apo = cell.stock(matrix, "zinc_free_afg3l2_hexamer", U)
parts: tuple[Component, ...] = (
    HexamerZincExchange(holo=homo.active, apo=apo, zinc=zinc).named("l03b_afg3l2_zinc_exchange"),
    Access(pool=apo).named("l03b_zinc_free_afg3l2_access"),
    degradation(apo, homo.loss, source="Same hepatocyte proxy loss as the loaded hexamer in l03_afg3l2."),
)
# Loaded hexamer and matrix zinc keep their owners' policies.
# Illustrative: pulse ZnT9 and compare active hexamer, mature MRPL32
# and retired MT-CO1. Loaded plus zinc-free hexamers change only by
# assembly, client capture and retirement.
start: dict[Stock, Quantity] = {apo: 0 * U}

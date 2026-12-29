"""R-HSA-188191 and doi:10.1038/nature02381. Late mitotic exit
window only. Model direct recognition of free SKP2 separately
from the RB1-assisted route in l09_skp2_apc. Assume rapid access of the existing APC and E2 pools to
nuclear SKP2. Restrict recognition to free receptor as for FBXW2,
with CKS1 availability implicit. Follow p27 commitment at fixed SKP2
input and varied FZR1. Each stage holds one APC, one SKP2 and i Ub.
After release carry the chain as one package into FBXW2's tagged pool.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l09_fzr1 as apc
from runs.contributions.l09_fbxw2 import client, tagged
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class Skp2Selection(apc.AuroraRecognition):
    source = "Assume 1 T unit encounter, 0.5/T escape and 1 T final release as for AURKA."


class Skp2Transfer(apc.AuroraTransfer):
    source = (
        "Borrow four Ub processive AURKA comparison at 1/(U T) per "
        "transfer. UBE2C starts and UBE2S extends. Chain length assumed."
    )


stages = tuple(cell.stock(nucleus, f"apc_cdh1_skp2_ub{i}", U) for i in range(5))
parts: tuple[Component, ...] = (
    Skp2Selection(ligase=apc.active, client=client, bound=stages[0], completed=stages[4], tagged=tagged),
    Access(pool=stages[0]).named("apc_skp2_access"),
    *(Skp2Transfer(current=stages[i], product=stages[i+1],
                   charged=apc.charged_s if i else apc.charged_c, idle=apc.ube2s if i else apc.ube2c)
      .named(f"apc_free_skp2_add_{i+1}") for i in range(4)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stages}

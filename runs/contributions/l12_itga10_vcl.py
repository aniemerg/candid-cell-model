"""PMID 9685391, collagen II recognition in chondrocytes.
PMID 19179532, talin stretching exposes vinculin-binding sites.
Extrapolate rod exposure to loaded human cartilage contacts after
both type II recognition and actin-associated talin engagement.
Omit this branch by setting association to zero for slack contacts.

Compare VCL available to paxillin and collagen accessible to MMP13
with fixed alpha10beta1 and increasing type II supply. Each retained
state holds one receptor, one TLN1, one VCL and three COL2A1 chains.
As in TalinAttachment polymer provides contacts without mass removal.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tln1 import TalinRetention, free
from runs.contributions.l02_itga10 import adhesion
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CartilageRetention(TalinRetention):
    source = (
        "Borrow one accessible vinculin site per talin with 1/(U T) "
        "capture and 4 T residence from alphaVbeta3. Assume vinculin "
        "release precedes matrix or talin dissociation."
    )


held = cell.stock(cytosol, "itga10_itgb1_tln1_col2_vcl", U)
parts: tuple[Component, ...] = (CartilageRetention(core=free, partner=adhesion, bound=held),)
start: dict[Stock, Quantity] = {held: 0 * U}

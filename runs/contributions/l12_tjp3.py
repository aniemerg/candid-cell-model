"""O95049. PMC2168087, recombinant PDZ1 binding to claudin tails.
Extend l01_tjp2's single accessible tail assumption to ZO-3. Compare
the ZO-1:ACTB and ZO-2:YAP pools at matched tail input. The loss of
free tails does not itself imply weaker epithelial barrier function.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_igsf5 import JunctionalMagi
from runs.contributions.l02_tjp1 import sites
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailBinding(JunctionalMagi):
    source = (
        "Reuse only the reversible 1:1 docking equation for a ZO-3 "
        "PDZ1 and one claudin tail. Assume the same 1/(U T) encounter "
        "and 0.5/T departure as ZO-1. Ignore second-domain pairing "
        "between neighboring scaffolds and turnover during this pulse."
    )


mobile = cell.stock(cytosol, "mobile_tjp3", U)
junction = cell.stock(cytosol, "claudin_tail_tjp3", U)
parts: tuple[Component, ...] = (TailBinding(ligand=sites, free=mobile, occupied=junction),)
# The shared tail balance includes this junction once. ZO-3 is conserved.
start: dict[Stock, Quantity] = {mobile: 0 * U, junction: 0 * U}

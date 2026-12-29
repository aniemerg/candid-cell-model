"""R-HSA-4084505 PMID 22493504. Represent perlecan heparan
sulfate binding to intact extracellular laminin with exposed LG4-5.
Select four gamma1-containing trimers before nidogen recruitment.
Assume one accessible perlecan patch per core and one trimer per
patch. Model the first contact only. Association with collagen IV
and further nidogen binding while occupied remain unresolved.

Compare FGF2 capture and DAG1 adhesion for matched intact HSPG2
with changing laminin supply. Each contact retains one core with
its HS chains and one intact laminin trimer. No core proteolysis
or glycan cleavage during the modeled residence.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_bcam import secreted as ln521
from runs.contributions.l02_hspg2 import perlecan
from runs.contributions.l02_integrin_ii import MatrixContact
from runs.contributions.l05_laminin211 import outside as ln211
from runs.contributions.l09_laminin511 import secreted as ln511
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin221 import secreted as ln221
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HsLaminin(MatrixContact):
    source = "Borrow sarcolemmal 1/(U T) capture and 10 T matrix residence. Assume equal LG exposure."


labels = ("211", "221", "511", "521")
states = tuple(cell.stock(cytosol, "matrix_perlecan_ln" + name, U) for name in labels)
parts: tuple[Component, ...] = (
    Access(pool=ln521).named("secreted_ln521_access"),
    *(HsLaminin(receptor=perlecan, matrix=pool, bound=held, release=0.1 / T).named("perlecan_ln" + name)
      for name, pool, held in zip(labels, (ln211, ln221, ln511, ln521), states)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

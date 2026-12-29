"""R-HSA-162798. Functional assignment to PIGN inferred from mouse
(Hong et al. 1999), PE donor inferred from yeast (Imhof et al. 2000).
Track only the acylated Man1 route. One PE transfers one headgroup
to the first mannose and releases one ER DAG. The acceptor now feeds
PIGV and competes indirectly with PIGG for the common luminal PE.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_pigw import man_acyl
from runs.contributions.l10_pigv import man1
from runs.contributions.l12_pigg import SecondMannoseTransfer, dag, donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FirstMannoseEtNP(SecondMannoseTransfer):
    source = (
        "R-HSA-162798. Borrow PIGG low-substrate 0.5/(U² T) "
        "for transfer to mannose one at matched active enzyme."
    )


pign = cell.stock(cytosol, "er_active_pign", U)
transfer = FirstMannoseEtNP(
    enzyme=pign, donor=donor, acceptor=man_acyl, modified=man1, dag=dag,
)
parts: tuple[Component, ...] = (
    transfer,
    synthesis(pign, 0.1 * U / T, source="Assume steady 1 U delivery as for PIGV."),
    degradation(pign, 0.1 / T, source="Borrow PIGG active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {pign: 1 * U}

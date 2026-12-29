"""ERK2-dependent Fra-2 persistence can redistribute nuclear JUN.

OPM-P01133-P15408. PMID 17081983 records growth factor response.
EGF is upstream and cannot transfer phosphate. PMID 23807221
Fig 2 supports direct ERK2 action. Borrow the stability effect of
the S320/T322 region from myogenic work. Count two regulatory
marks without assigning human site numbers, order or exclusivity.
No inference that EGF specifically accounts for this entire pair.
doi:10.1111/febs.16187 motivates a nuclear JUN partner pool outside
the nucleolus. Assume unchanged affinity across phosphorylation.

Compare 0 and 0.5 U Fra-2 at matched active nuclear ERK2 and JUN.
Follow available JUN for COP1 and FOS in a coexpressing context.
One JUN per dimer, one ATP consumed per mark. Count one phosphate
in intermediate and two in stable states including bound material.
Assume a short pulse with no reset. Phosphates retire with lost
protein. Only free chains turn over or gain new marks.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, atp_c, adp_c
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_cop1 import client as jun
from runs.contributions.l12_dusp1 import marked as erk2
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class Fra2Transfer(CadherinTailTransfer):
    source = "PMID 23807221. Borrow c-Fos S374 1/(U T) transfer and 1 U ATP midpoint."


plain, single, stable = (cell.stock(nucleus, f"fosl2_{n}p", U) for n in range(3))
parts: tuple[Component, ...] = (
    synthesis(plain, 0 * U / T, source="Optional myogenic nuclear Fra-2 pulse."),
    Fra2Transfer(kinase=erk2, before=plain, after=single, atp=atp_c, adp=adp_c).named("fra2_first"),
    Fra2Transfer(kinase=erk2, before=single, after=stable, atp=atp_c, adp=adp_c).named("fra2_second"),
)
start: dict[Stock, Quantity] = {}
for index, chain in enumerate((plain, single, stable)):
    pair = cell.stock(nucleus, f"fosl2_{index}p_jun", U)
    start.update({chain: 0 * U, pair: 0 * U})
    parts += (
        degradation(chain, (0.125 if index == 2 else 0.25) / T,
                    source="Assume 4 T as for FOS, doubled after both marks."),
        RemodelerAccess(pool=chain).named(f"fra2_{index}_access"),
        NucleosomeContact(reader=jun, free=chain, bound=pair).named(f"fra2_{index}_jun"),
    )

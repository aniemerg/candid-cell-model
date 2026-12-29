"""Cytosolic PANK1 beta provides a less feedback-sensitive route to PPCS.

At fixed pantothenate entry, compare total ligation and cysteine use
while raising acetyl-CoA. Count one vitamin per precursor or ligated
product and one ATP-to-ADP event per phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_naa80 import donor
from runs.contributions.l06_pank2 import PantothenateKinase, pantothenate, precursor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class CytosolicPankOne(PantothenateKinase):
    source = (
        "Q8TE04 RHEA:16373 PMID 14523052. PMC4948118 summarizes "
        "PanK1 beta as least sensitive to acetyl-CoA (IC50 ~5 micromolar). "
        "Use ranking only. Assume fivefold lower competitive weight than "
        "PANK2 with the same synthetic 1 U ATP and 0.5 U vitamin "
        "midpoints, 1/T turnover per active dimer and buffered Mg. "
        "Exclude the nuclear alpha isoform."
    )


enzyme = cell.stock(cytosol, "active_pank1_beta_dimer", U)
parts: tuple[Component, ...] = (
    CytosolicPankOne(dimer=enzyme, substrate=pantothenate, precursor=precursor,
                     inhibitor=donor, atp=atp_c, adp=adp_c, competition=0.2),
    synthesis(enzyme, 0.025 * U / T, source="Match the 0.25 U PANK3 cohort."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T PANK3 lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0.25 * U}

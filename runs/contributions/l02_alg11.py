"""Consume the completed ALG2 branch in two more GDP-mannose transfers.

R-HSA-446208 and the following second-arm addition are already
represented by l11_alg1. Keep its pooled M2 isomers and require both
arms for ALG11 extension on the cytosolic ER face. Human fibroblast
lipid-linked oligosaccharide profiles (PMID 20080937) support distinct
M3 and M4 intermediates. NCBI Gene 440138 assigns both additions to
ALG11. Hold M5 before translocation, separate from lumenal donors.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_cyclase import gdp
from runs.contributions.l11_alg1 import MannoseTransfer, m3
from runs.contributions.l12_gmds import mannose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Alpha12Transfer(MannoseTransfer):
    source = (
        "PMID 20080937. Assume two distributive alpha1,2 transfers, "
        "one GDP per addition. Borrow ALG2 1/T unit input activity "
        "for each step. Donor allocation shared with upstream transfer."
    )


active = cell.stock(cytosol, "er_active_alg11", U)
m4 = cell.stock(cytosol, "er_man4_glcnac2_pp_dol", U)
m5 = cell.stock(cytosol, "er_man5_glcnac2_pp_dol", U)
fourth = Alpha12Transfer(enzyme=active, acceptor=m3, product=m4, donor=mannose,
                         released=gdp).named("alg11_fourth")
fifth = Alpha12Transfer(enzyme=active, acceptor=m4, product=m5, donor=mannose,
                        released=gdp).named("alg11_fifth")
parts: tuple[Component, ...] = (
    fourth, fifth,
    synthesis(active, 0.05 * U / T, source="Assume steady insertion at 1 U."),
    degradation(active, 0.05 / T, source="Borrow ALG2 mean lifetime of 20 T."),
)
# Compare M5 accumulation at equal chitobiose and GDP-Man pulses with
# different ALG2 supply. Add M4 + M5 to carrier count and 4*M4 + 5*M5
# to mannose equivalents measured against cumulative GDP release.
start: dict[Stock, Quantity] = {active: 1 * U, m4: 0 * U, m5: 0 * U}

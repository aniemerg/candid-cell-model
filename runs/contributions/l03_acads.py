"""Human short-chain beta oxidation with ACADS P16219 RHEA:47196.

Carry the C6 product of ACAA2 through a second turn using existing
MCAD, ECHS1, HADH and ACAA2. Assign the final straight C4 substrate
to ACADS, distinct from ACAD8 branched isobutyryl-CoA. Newly formed
crotonyl-CoA feeds the existing ECHS1/HADH/ACAT1 path. In isolation
one C6 plus two free CoA yields three acetyl-CoA, two NADH and four
ETF semiquinones by the end of both turns. Omit reverse flux.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_acaa2 import crotonyl, hadh
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_pdk4 import acetyl_coa, coa
from runs.contributions.l09_echs1 import Thiolysis, active as acaa2, shortened
from runs.contributions.l10_etf import ETFReduction, mcad, oxidized, radical
from runs.contributions.l10_hsd17b10 import MediumChainOxidation, echs1
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class C6Entry(ETFReduction):
    source = "P11310. Assume dilute hexanoyl-CoA and borrow the C8 ETF transfer coefficient."


class C6Oxidation(MediumChainOxidation):
    source = "P30084 and Q16836. Assume equal C6 and C4 hydration and 3S oxidation rates."


class C6Thiolysis(Thiolysis):
    source = "P42765. Reuse the C8 free CoA response for 3-oxohexanoyl-CoA cleavage."


class C4Entry(ETFReduction):
    source = (
        "P16219 PMIDs 11134486 and 21237683. Assume FAD-loaded "
        "ACADS sites and transfer to two one-electron ETF acceptors. "
        "Borrow the 0.2/(U^2 T) MCAD encounter coefficient."
    )


active, enoyl, hydroxy, keto, butyryl = (
    cell.stock(matrix, name, U) for name in (
        "active_acads_sites", "trans_2_hexenoyl_coa", "hydroxyhexanoyl_coa_3s",
        "oxohexanoyl_coa_3", "butyryl_coa",
    )
)
entry = C6Entry(active=mcad, donor=shortened, enoyl=enoyl, oxidized=oxidized, radical=radical)
middle = C6Oxidation(hydratase=echs1, enzyme=hadh, enoyl=enoyl, hydroxy=hydroxy,
                     keto=keto, oxidized=nad, reduced=nadh)
# The inherited C8 and C6 argument names denote substrate and shortened product.
split = C6Thiolysis(enzyme=acaa2, c8=keto, free=coa, c6=butyryl, c2=acetyl_coa)
last = C4Entry(active=active, donor=butyryl, enoyl=crotonyl, oxidized=oxidized, radical=radical)
# Measured: non-dividing primary human hepatocyte ACADS half-lives 167.051
# and 225.256 h (Mathieson et al., PMID 29449567, row 46, gene-level).
# Mean on a 10 min per T clock, replacing the borrowed 10 T HADH lifetime.
loss = 0.693147 / (196.1535 * 6 * T)
parts: tuple[Component, ...] = (
    entry, middle, split, last,
    synthesis(active, loss * (1 * U), source="Assume balanced import and assembly at unit active sites."),
    degradation(active, loss, source="Measured hepatocyte half-life, PMID 29449567 row 46."),
)
start: dict[Stock, Quantity] = {
    active: 1 * U, enoyl: 0 * U, hydroxy: 0 * U, keto: 0 * U, butyryl: 0 * U,
}

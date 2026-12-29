"""Q92990 isoform 1. PMID 22405651 reports RBX1 inhibition and
CRL-dependent FBXW7 turnover in cells. PMID 22748924 resolves E2
site occlusion. Model the acute nuclear-accessible fraction only.
Count FBXW7 in free receptor, active ligase and masked ligase. Existing
assembled loss now acts only while unmasked, lumping self-turnover.
MYC and cyclin E tagging see only the active fraction. Chronic changes
in total cullin abundance are outside this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_b56a import ligase
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class RingMask(InhibitorBinding):
    source = (
        "One GLMN per assembled SCF RBX1. Assume 1 T capture at "
        "unit partner and 2 T residence, matching receptor exchange "
        "and shorter than the existing 10 T assembled lifetime."
    )


glmn = cell.stock(nucleus, "available_glmn_isoform1", U)
masked = cell.stock(nucleus, "glmn_scf_fbxw7", U)
parts: tuple[Component, ...] = (
    RingMask(inhibitor=glmn, partner=ligase, bound=masked),
    Access(pool=glmn).named("glmn_access"),
    synthesis(glmn, 0 * U / T, source="Optional nuclear GLMN pulse."),
    degradation(glmn, 0.1 / T, source="Borrow 10 T SCF lifetime for free GLMN."),
)
start: dict[Stock, Quantity] = {glmn: 0 * U, masked: 0 * U}

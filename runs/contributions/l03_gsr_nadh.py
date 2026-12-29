"""Human-GEM MAR03869, RHEA:75701. Reuse the mitochondrial
GSR cohort and GLRX2 disulfide. Follow the NADH branch only
on capacity left by NADPH. Preserve matrix NAD and NADP totals
independently, without exchanging cofactors with the cytosol.
"""

from cellmodel import Component, Quantity, Stock
from runs.contributions.l02_glrx2 import oxidized, reduced
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l03_p5cs import nadph
from runs.contributions.l06_gsr import matrix_gsr
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gsr import AlternativeReduction


# Transfer the cytosolic assumptions (0.1/T, 1 U NADH midpoint)
# to the matrix in the absence of isoform-specific kinetics.
# Under NADPH limitation each extra GSSG reduction restores two
# GSH for GLRX2 and diverts one NADH from respiratory complex I.
parts: tuple[Component, ...] = (
    AlternativeReduction(enzyme=matrix_gsr, oxidized=oxidized, reduced=reduced,
                         preferred=nadph, donor=nadh, spent=nad).named("matrix_gsr_nadh"),
    Access(pool=oxidized).named("matrix_gssg_access"),
)
start: dict[Stock, Quantity] = {}

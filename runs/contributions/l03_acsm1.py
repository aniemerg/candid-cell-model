"""MAR00742 RHEA:46173 Q08AH1. PMID 10434065 supports human
mitochondrial ACSM1 activation of C4 through C10 acids. Select
two straight-chain ACOT9 products with optional ACSM6 competition
for C4 only. Assume Mg and potassium permissive. Q08AH1 reports
118 nmol/min/mg for hexanoate, insufficient to set active U or T.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions import l03_acsm3 as ref
from runs.contributions.l03_acsm6 import acid as butyrate, butyryl
from runs.contributions.l03_acot9_c6 import acid as hexanoate, shortened
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ACSM1Activation(ref.BranchedActivation):
    source = (
        "Assume the ACSM3 1 T waits at unit acid and CoA and 3 U ATP. "
        "Omit chain preference. Both acyl adenylates occupy the same "
        "site pool until transfer to CoA."
    )


active = cell.stock(matrix, "active_acsm1", U)
c4 = cell.stock(matrix, "acsm1_butyryl_amp", U)
c6 = cell.stock(matrix, "acsm1_hexanoyl_amp", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("acsm1_access"),
    Access(pool=butyrate).named("matrix_butyrate_access"),
    synthesis(active, 0 * U / T, source="Optional preassembled matrix cohort."),
    degradation(active, 0.05 / T, source="Borrow ACSM6 free-site lifetime of 20 T."),
    *(ACSM1Activation(active=active, acid=acid, intermediate=held, product=ester,
                      free=ref.coa, atp=ref.atp_m, amp=ref.amp, ppi=ref.ppi).named(label)
      for label, acid, held, ester in (
          ("acsm1_c4", butyrate, c4, butyryl),
          ("acsm1_c6", hexanoate, c6, shortened),
      )),
)
# At fixed butyrate vary hexanoate and compare ACADS and MCAD input.
# Every closed ACOT9 loop consumes ATP to AMP and PPi without net
# carbon loss. PPi minus AMP release counts occupied intermediates.
start: dict[Stock, Quantity] = {active: 0 * U, c4: 0 * U, c6: 0 * U}


# ACSM1 (UniProt Q08AH1, RHEA:48340) supplies the matrix pool read by ACSM1Activation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and matrix location. Assume
# shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "ACSM1", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

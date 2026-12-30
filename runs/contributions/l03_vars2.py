"""Q5ST30 RHEA:10704 PMID 24827421. Count only mature soluble
mt-tRNA Val, excluding any incorporated into large ribosomal subunits.
Reuse YARS2 stoichiometry with valine in the amino acid slot and
the same TUFM pool (NCBI Gene 7284). Equal coefficients form a
neutral comparison without inferring substrate specificity.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l03_bcat2 import valine
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l03_yars2 import TyrosineLoading, factor
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.contributions.l12_mocs1 import gtp
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


active, free, charged, held = (
    cell.stock(matrix, name, U) for name in (
        "active_vars2", "trna_val", "val_trna_val", "tufm_gtp_val_trna",
    )
)
route = TyrosineLoading(sites=active, tyr=valine, free=free, charged=charged, atp=atp_m,
                        amp=amp, ppi=ppi, factor=factor, gtp=gtp, held=held).named("valine_loading")
# Mathieson PMID 29449567 Data 2 row 5306, primary hepatocytes,
# mean of 48.752 and 46.32 h. Proxy for imported active sites
# with local 10 min/T assumption, six T per hour.
loss = 0.693147 / (47.536 * 6 * T)
parts: tuple[Component, ...] = (
    route, Access(pool=valine).named("matrix_valine_access"),
    Access(pool=factor).named("apo_tufm_access"),
    synthesis(active, loss * (1 * U), source="Balance unit matrix VARS2."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# At fixed valine import vary VARS2. Each charged or held Val
# diverts one valine from BCAT2 and accounts for one AMP and PPi.
start: dict[Stock, Quantity] = {active: 1 * U, free: 1 * U, charged: 0 * U, held: 0 * U}


# VARS2 (UniProt Q5ST30, RHEA:10704) supplies the matrix pool read by TyrosineLoading.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "VARS2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

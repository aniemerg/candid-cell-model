"""Q9HA77 RHEA:17773 PMID 29079736. Follow canonical cysteine
charging in the matrix, excluding persulfide chemistry. Reuse the
cysteine allocation shared with NFS1 and iron-sulfur assembly.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l01_niaufx import cys
from runs.contributions import l03_aars2 as previous
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysteineCharging(previous.AlanineCharging):
    source = (
        "Q9HA77. Borrow matrix AARS2 dilute charging coefficient "
        "0.1/(U³ T) for free cysteine. Assume competent imported "
        "sites and buffered Mg. One ATP becomes AMP and PPi."
    )


class CysExtension(previous.AlaExtension):
    source = "Borrow AARS2 tracer extension at 1/T for unit charged tRNA and ribosomes."


active, free, charged, product = (
    cell.stock(matrix, name, U) for name in (
        "active_cars2", "trna_cys", "cys_trna_cys", "cys_extended_peptide",
    )
)
charging = CysteineCharging(enzyme=active, amino=cys, free=free, loaded=charged,
                            atp=previous.atp_m, amp=previous.amp, ppi=previous.ppi)
elongation = CysExtension(ribosomes=previous.small, donor=charged, free=free,
                          acceptor=previous.product, product=product)
# PMID 29449567 Data 2 row 671 hepatocyte half-lives 120.926
# and 101.681 h. Use the mean with local AARS2 mapping 10 min/T.
loss = 0.693147 / (111.3035 * 6 * T)
parts: tuple[Component, ...] = (
    charging, elongation,
    # Canonical charging here and persulfidyl charging in
    # l03_cars2_persulfide both draw on free tRNA-Cys.
    Access(pool=free).named("l03b_trna_cys_access"),
    synthesis(active, loss * (1 * U), source="Assume unit matrix enzyme maintenance."),
    degradation(active, loss, source="Human hepatocyte CARS2 proxy above."),
)
# At fixed cysteine compare cluster loading. One sulfur per charged
# carrier and per completed extension is unavailable to NFS1.
start: dict[Stock, Quantity] = {active: 1 * U, free: 1 * U, charged: 0 * U, product: 0 * U}


# CARS2 (UniProt Q9HA77, RHEA:17773) supplies the matrix pool read by CysteineCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "CARS2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

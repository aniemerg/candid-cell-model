"""Q5JTZ9 RHEA:12540 PMID 21549344. Matrix alanyl-tRNA synthetase
draws on imported and transaminase-derived alanine. Follow cognate
charging only. Recycle the tRNA on extension of the GATB tracer.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l01_niaufx import ala
from runs.contributions.l03_ears2 import GluElongation
from runs.contributions.l03_gatb import extended
from runs.contributions.l03_mrps10 import small
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlanineCharging(Component):
    source = (
        "Borrow RARS2 0.1/(U³ T) dilute coefficient. Lump activation "
        "and transfer and assume adequate Mg. Ignore editing costs."
    )
    enzyme: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * enzyme * amino * free * atp,
        per_cycle=[spend(1, amino), move(1, free, loaded), move(1, atp, amp), form(1, ppi)],
        publish_extent=True,
    )


class AlaExtension(GluElongation):
    source = "Borrow EARS2 illustrative extension scale and implicit elongation energy."


active, free, charged, product = (
    cell.stock(matrix, name, U) for name in (
        "active_aars2", "trna_ala", "ala_trna_ala", "ala_extended_peptide",
    )
)
charging = AlanineCharging(enzyme=active, amino=ala, free=free, loaded=charged,
                           atp=atp_m, amp=amp, ppi=ppi)
elongation = AlaExtension(ribosomes=small, donor=charged, free=free, acceptor=extended,
                          product=product)
# Mathieson PMID 29449567 Data 2 row 10 nondividing human hepatocytes
# 117.362 and 123.977 h. Borrow l03_acsf2 10 min/T mapping locally.
loss = 0.693147 / (120.6695 * 6 * T)
parts: tuple[Component, ...] = (
    charging, elongation, Access(pool=ala).named("matrix_alanine_access"),
    # The cysteine and persulfidyl-cysteine extensions of l03_cars2 and
    # l03_cars2_persulfide both lengthen this peptide tracer.
    Access(pool=product).named("l03b_ala_extended_peptide_access"),
    synthesis(active, loss * (1 * U), source="Assume unit competent delivery balance."),
    degradation(active, loss, source="Hepatocyte AARS2 turnover proxy above."),
)
# At fixed SFXN1 input vary GPT2. Free plus charged is constant.
# Charged plus newly extended chains counts alanine use by AARS2.
start: dict[Stock, Quantity] = {active: 1 * U, free: 1 * U, charged: 0 * U, product: 0 * U}


# AARS2 (UniProt Q5JTZ9, RHEA:12540) supplies the matrix pool read by AlanineCharging.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "AARS2", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

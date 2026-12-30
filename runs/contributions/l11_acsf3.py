"""Matrix malonate pulse upstream of MCAT and OXSM.

At zero initial donor compare MCAT loading with ligation off and on.
Each ligation holds one CoA until transfer to ACP. Matrix AMP and PPi
increments from this route equal its extent, as does malonate loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_mcat import donor
from runs.contributions.l03_pdk4 import coa
from runs.contributions.l03_rars2 import amp, ppi
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MatrixMalonateActivation(Component):
    source = (
        "Q4G176 R03 GO:0090409 RHEA:32139. PMID 21846720, recombinant "
        "human ACSF3 and HEK293T mitochondrial assays support malonate "
        "activation. Restrict to malonate with no added methylmalonate. "
        "Lump adenylation and transfer. Assume low substrate occupancy "
        "and unit-input turnover matching downstream MCAT at 1/T. "
        "No assumption that ACSF3 is the sole matrix donor source."
    )
    enzyme: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    ligate = cycle(rate=activity * enzyme * acid * coa * atp,
                   per_cycle=[spend(1, acid), move(1, coa, donor),
                              move(1, atp, amp), form(1, ppi)], publish_extent=True)


active = cell.stock(matrix, "active_acsf3", U)
malonate = cell.stock(matrix, "malonate", U)
route = MatrixMalonateActivation(enzyme=active, acid=malonate, coa=coa,
                                 atp=atp_m, donor=donor, amp=amp, ppi=ppi)
supply = synthesis(active, 0.05 * U / T, source="Assume steady unit ACSF3 after mitochondrial import.")
loss = degradation(active, 0.05 / T, source="Borrow illustrative 20 T lifetime from MCAT.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, malonate: 0 * U}


# ACSF3 (UniProt Q4G176, RHEA:33639) supplies the matrix pool read by
# MatrixMalonateActivation.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_acsf3 = measured_lifetime("ACSF3", active)
parts = life_acsf3.renew(parts)
start.update(life_acsf3.start)
expression_birth = expression_sources.replace_supply(
    parts, "ACSF3", life_acsf3.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

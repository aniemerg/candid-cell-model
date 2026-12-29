"""Q0P651 RHEA:32935 PMID 40903572 supports ABHD18 hydrolysis of
cardiolipin to monolysocardiolipin. Track the PG34:1-derived cohort
from CRLS1. Use IMS-facing tafazzin to reacylate MLCL from imported
PC (Q16635). Assume rapid leaflet access, transferable oleoyl chain
and a short forward pulse. Released fatty acid identity unresolved.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_serac1 import first
from runs.contributions.l03_stard7 import inner
from runs.contributions.l03_tafazzin import active as tafazzin, PgDonation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CardiolipinCleavage(Component):
    source = (
        "Assume accessible nascent lipid, buffered water and protons. "
        "Use 1 T deacylation at unit ABHD18 to match downstream "
        "tafazzin transfer at unit PC and enzyme."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    lyso: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * lipid,
                      per_cycle=[move(1, lipid, lyso), form(1, acid)], publish_extent=True)


class PCRepair(PgDonation):
    source = "Q16635. Borrow dilute PG donation scale 1/(U² T) for PC to MLCL transfer."


active, lyso, acid, lpc, product = (
    cell.stock(matrix, name, U) for name in (
        "active_abhd18", "mlcl_from_pg34_1", "abhd18_released_fatty_acid",
        "imm_lyso_pc", "oleoyl_remodeled_cl_from_pg34_1",
    )
)
release = CardiolipinCleavage(enzyme=active, lipid=first, lyso=lyso, acid=acid)
repair = PCRepair(enzyme=tafazzin, donor=inner, acceptor=lyso, lyso=lpc, product=product)
parts: tuple[Component, ...] = (
    release, repair, Access(pool=inner).named("inner_membrane_oleoyl_pc_access"),
    synthesis(active, 0.05 * U / T, source="Balance unit competent hydrolase."),
    degradation(active, 0.05 / T, source="Borrow CRLS1 lifetime of 20 T."),
)
# At fixed CRLS1 formation vary STARD7. First + lyso + product
# counts the PG34:1 cohort. Each repaired lipid consumes one PC
# and leaves one LPC. The hydrolysis product carries the fourth chain.
start: dict[Stock, Quantity] = {active: 1 * U, lyso: 0 * U, acid: 0 * U, lpc: 0 * U, product: 0 * U}

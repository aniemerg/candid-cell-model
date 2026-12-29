"""P37023. Optional endothelial surface pulse. PDB 4FAO supports
BMP9 dimer with two ALK1 and two ActRIIB ectodomains. David et al.,
Blood 109 (2007) 1953–1961, show BMP9-dependent SMAD1/5/8 phosphorylation
in microvascular endothelial cells. Follow only the SMAD1 branch.

Compare SMAD4 complexes with versus without ALK1 at fixed BMP2 drive.
One receptor unit counts one preassembled complex in both states.
Activation consumes two ATP per complex. Each committed SMAD1 gains
two phosphates, leaving the active receptor and ligand intact.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_acvr2a import smad1, smad1_p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndothelialAlk1(Component):
    source = (
        "Treat ActRIIB as constitutively competent in the complex. "
        "Pool one effective activation phosphate per ALK1 chain, "
        "ignoring other sites and reversal. Assume 1/T activation at "
        "unit ATP. Borrow ALK2 turnover 0.5/T per active chain at unit "
        "SMAD1 and ATP. Buffer protons and Mg. SMAD1 allocation in "
        "l06_sostdc1. Surface loss removes all bound partners together."
    )
    poised: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activation = parameter(1 / (U * T), nonnegative=True)
    writing = parameter(0.5 / (U * U * T), nonnegative=True)
    prime = cycle(rate=activation * poised * donor,
                  per_cycle=[move(1, poised, active), move(2, donor, spent)], publish_extent=True)
    signal = cycle(rate=2 * writing * active * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(2, donor, spent)], publish_extent=True)


poised = cell.stock(cytosol, "surface_bmp9_actriib_alk1", U)
active = cell.stock(cytosol, "surface_bmp9_actriib_alk1_p", U)
route = EndothelialAlk1(poised=poised, active=active, substrate=smad1, product=smad1_p,
                        donor=atp_c, spent=adp_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=poised).named("alk1_activation_and_loss"),
    synthesis(poised, 0 * U / T, source="Optional preassembled complex pulse."),
    degradation(poised, 0.1 / T, source="Borrow ACVR2A surface lifetime of 10 T."),
    degradation(active, 0.1 / T, source="Assume activation leaves lifetime unchanged."),
)
start: dict[Stock, Quantity] = {poised: 0 * U, active: 0 * U}

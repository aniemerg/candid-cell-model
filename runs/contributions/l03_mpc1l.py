"""P0DKB6 RHEA:64720 PMIDs 27317664 and 35278701. Select the
germ-cell MPC1L:MPC2 heterodimer with finite inserted subunits.
Only free MPC2 outside existing somatic carrier units can assemble.
No default overlap of the two expression contexts is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pdk4 import gradient, substrate, mpc
from runs.contributions.l03_pdk4 import ims_pyruvate as pyruvate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l09_turnover import Access


class AlternateMPC(Component):
    source = (
        "Assume unit-input 1 T assembly and stable free subunits "
        "over the pulse. Borrow somatic MPC 1 U pyruvate midpoint, "
        "8 U drive midpoint and 2/T maximal turnover. Buffer matrix "
        "protons, spending one gradient equivalent per pyruvate."
    )
    variant: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    drive: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    assemble = cycle(rate=binding * variant * partner,
                     per_cycle=[spend(1, variant), spend(1, partner), form(1, carrier)])
    enter = cycle(
        rate=turnover * carrier * outside / (1 * U + outside) * drive / (8 * U + drive),
        per_cycle=[move(1, outside, inside), spend(1, drive)], publish_extent=True,
    )


class SomaticMPC(Component):
    source = (
        "Reactome R-HSA-372342, PMID 35278701. One MPC1 per MPC2. "
        "Assume 0.2 U of each free and 1 U assembled initially. "
        "1.25/(U T) then replaces 0.05 U/T of lost heterodimer. "
        "PMID 29449567 hepatocyte MPC2 half-life ~409 h is gene-level "
        "and T is uncalibrated, so retain the illustrative lifetime."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1.25 / (U * T), nonnegative=True)
    pair = cycle(rate=association * first * second,
                 per_cycle=[spend(1, first), spend(1, second), form(1, assembled)],
                 publish_extent=True)


first = cell.stock(matrix, "free_mpc1", U)
variant = cell.stock(matrix, "free_mpc1l", U)
partner = cell.stock(matrix, "free_mpc2", U)
active = cell.stock(matrix, "active_mpc1l_mpc2", U)
route = AlternateMPC(variant=variant, partner=partner, carrier=active,
                     outside=pyruvate, inside=substrate, drive=gradient)
parts: tuple[Component, ...] = (
    SomaticMPC(first=first, second=partner, assembled=mpc),
    Access(pool=partner).named("free_mpc2_access"),
    synthesis(first, 0.05 * U / T, source="Assumed MPC1 insertion balancing basal pairing."),
    synthesis(partner, 0.05 * U / T, source="Assumed shared MPC2 insertion matching MPC1."),
    route, degradation(active, 0.05 / T, source="Borrow somatic complex 20 T lifetime."),
)
# A variant pulse diverts partner from somatic replacement. Count
# free MPC2 plus both dimers against insertion and complex losses.
start: dict[Stock, Quantity] = {first: 0.2 * U, partner: 0.2 * U, variant: 0 * U, active: 0 * U}

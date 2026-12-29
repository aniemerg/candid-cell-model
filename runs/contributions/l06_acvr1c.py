"""Compare SMAD4 recruitment across ALK7 amounts with matched
activin B. Keep receptor pairs already serving BMP9 distinct. Count
one mature betaB homodimer and one ActRIIA pair per captured state,
plus one ALK7 pair from recruitment. Two effective phosphates on
activated receptor, two per SMAD2. Closed surface pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_tgfbr1 import smad2, dual
from runs.contributions.l12_mstn import AlkFourSignal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActivinBAssembly(Component):
    source = (
        "Q8NER5, PMIDs 15196700 and 27340210. Choose the activin B "
        "ActRIIA and ALK7 combination. Assume paired receptor units "
        "as for myostatin, type II first at unit association scales, "
        "stable assembly over this pulse. Exclude other ligands."
    )
    ligand: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    poised: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=bind * ligand * second,
                    per_cycle=[move(1, ligand, captured), spend(1, second)])
    recruit = cycle(rate=bind * captured * first,
                    per_cycle=[move(1, captured, poised), spend(1, first)], publish_extent=True)


class AlkSevenSignal(AlkFourSignal):
    source = (
        "Transfer the ALK4 activation and SMAD2 double transfer scales "
        "to ALK7. Pool receptor phosphorylation by ActRIIA as one "
        "effective event per chain. Select SMAD2 from the SMAD2/3 response."
    )


ligand, two, one, captured, poised, active = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "external_activin_b", "surface_actriia_pairs", "surface_alk7_pairs",
        "activin_b_actriia", "activin_b_actriia_alk7", "activin_b_actriia_alk7_p",
    )
)
parts: tuple[Component, ...] = (
    ActivinBAssembly(ligand=ligand, second=two, first=one, captured=captured, poised=poised),
    AlkSevenSignal(poised=poised, active=active, substrate=smad2, product=dual, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

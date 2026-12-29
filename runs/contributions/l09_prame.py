"""P78395. PMID 16179254 reports ligand-dependent RAR association
and repression by PRAME. Transfer only the molecular interaction to
a supplied nuclear cohort. Model Polycomb availability as permissive.
No evidence here for CUL2-mediated destruction of RAR. Compare
p300 occupancy and induced RNA at fixed retinoate and variable PRAME.
Include paused in RARB2 site, receptor pair and PRAME totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_rxra import bound
from runs.contributions.l10_aldh1a3 import acid
from runs.nuclear_inventory import cell, nucleus


class RetinoidRepression(Component):
    source = (
        "Assume one PRAME per bound RARalpha-RXRalpha and exclusive "
        "competition with p300 and SMRT. Borrow the ALDH1A3 0.1 U "
        "ligand midpoint and rapid exchange assumption at dilute sites. "
        "Match p300 association at saturating ligand and 2 T residence."
    )
    occupied: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    repressor: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=binding * occupied * repressor * ligand / (0.1 * U + ligand),
                    per_cycle=[move(1, occupied, paused), spend(1, repressor)], publish_extent=True)
    detach = cycle(rate=release * paused,
                   per_cycle=[move(1, paused, occupied), form(1, repressor)])


repressor = cell.stock(nucleus, "available_prame", U)
paused = cell.stock(nucleus, "rarb2_rar_rxr_prame", U)
parts: tuple[Component, ...] = (
    RetinoidRepression(occupied=bound, ligand=acid, repressor=repressor, paused=paused),
)
start: dict[Stock, Quantity] = {repressor: 0 * U, paused: 0 * U}

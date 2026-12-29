"""Optional cardiac UCN2 pulse. Compare PLN Ser16 and SERCA uptake at
fixed adrenergic input. Count one ligand and receptor in occupied and
one GTP exchanged for GDP per Gs activation. PKA owns PLN transfer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_adrb1 import beta2, partner
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class UrocortinResponse(Component):
    source = (
        "PMID 20942811 mouse ventricular myocytes, CRF2-mediated "
        "cAMP/PKA response and PLN Ser16 phosphorylation. PMC30227 "
        "UCN2 selectivity. Assume 1:1 CRHR2 binding, 2 T residence "
        "and 1 U binding midpoint. The mouse 19 nM contractile EC50 "
        "cannot set human occupancy. Borrow ADRB1 Gs exchange scale "
        "and shared cyclase. No separate CaMKII branch."
    )
    receptor: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    trimer: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activation = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * receptor * ligand,
                 per_cycle=[move(1, receptor, occupied), spend(1, ligand)])
    leave = cycle(rate=escape * occupied, per_cycle=[move(1, occupied, receptor), form(1, ligand)])
    exchange = cycle(rate=activation * occupied * trimer * donor,
                     per_cycle=[move(1, trimer, alpha), form(1, pair), move(1, donor, released)],
                     publish_extent=True)


receptor, ligand, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in ("surface_crhr2", "ucn2_outside", "ucn2_crhr2")
)
parts: tuple[Component, ...] = (
    UrocortinResponse(receptor=receptor, ligand=ligand, occupied=occupied, trimer=beta2.trimer,
                      alpha=beta2.active, pair=partner, donor=gtp, released=gdp),
    Access(pool=receptor).named("crhr2_binding_or_loss"),
    synthesis(receptor, 0 * U / T, source="Optional cardiac surface input."),
    degradation(receptor, 0.1 / T, source="Borrow cyclase free lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

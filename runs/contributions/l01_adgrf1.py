"""Optional neuronal membrane pulse. Exclude secreted isoform 2.

Compare Gs availability for other receptors and cAMP synthesis
at matched synaptamide and varying receptor. Bound ligand stays
through exchange. Hydrolysis and partner recycling remain shared.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_gnao1 import partner
from runs.contributions.l12_adrb2 import trimer, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SynaptamideCapture(SkaPairing):
    source = (
        "Q5T601 PMID 27759003 synaptamide recognition and neuronal "
        "cAMP response. Assume 1:1 surface binding with 1/(U T) "
        "association and 0.5/T escape. Ignore basal activity."
    )


class GprExchange(Component):
    source = (
        "PMID 35418679 Gs branch. Borrow beta1 effective exchange "
        "1/(U² T), releasing GDP and beta-gamma together."
    )
    occupied: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    stimulated: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    rate = parameter(1 / (U * U * T), nonnegative=True)
    load = cycle(rate=rate * occupied * resting * donor,
                 per_cycle=[move(1, resting, stimulated), form(1, partners), move(1, donor, released)],
                 publish_extent=True)


ligand, surface, occupied = (cell.stock(cytosol, label, U) for label in
    ("outside_synaptamide", "surface_adgrf1", "synaptamide_adgrf1"))
parts: tuple[Component, ...] = (
    SynaptamideCapture(first=surface, second=ligand, pair=occupied),
    GprExchange(occupied=occupied, resting=trimer, stimulated=active, partners=partner,
                donor=gtp, released=gdp),
    Access(pool=surface).named("adgrf1_access"),
    synthesis(surface, 0 * U / T, source="Optional neuronal surface pulse."),
    degradation(surface, 0.05 / T, source="Borrow DRD5 free lifetime 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (ligand, surface, occupied)}

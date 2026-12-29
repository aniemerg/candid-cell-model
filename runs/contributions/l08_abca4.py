"""MAR09903. Replace extracellular retinal uptake with disc leaflet
transfer in the rod pulse. PMID 22735453 reconstitution supports
NRPE import and doi:10.1038/s41467-021-24194-6 resolves substrate
in human ABCA4. Resolve phosphatidylethanolamine (PE) on both sides.
Lump passive retinal partition and lumenal Schiff base formation
into one capture. Assume rapid hydrolysis on the cytoplasmic face.

Seed lumenal PE with the existing pigment pulse. Compare RDH8
retinol yield with varying pump, counting one retinal and one PE in
each trapped adduct. No PE return or PE-only transport in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_rdh8 import aldehyde
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DiscImport(Component):
    source = (
        "Assume capture competes with RDH8 at 1 U PE and slow spontaneous "
        "release matching inner transfer. Assume one ATP per net flip per "
        "MAR09903, rapid ciliary ATP access and 1/T pump turnover at unit "
        "substrates in the dilute regime. Buffer solvent and protons."
    )
    pump: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    trapped: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    associate = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=associate * available * lumen,
                    per_cycle=[move(1, available, trapped), spend(1, lumen)],
                    publish_extent=True)
    reverse = cycle(rate=release * trapped,
                    per_cycle=[move(1, trapped, available), form(1, lumen)],
                    publish_extent=True)
    flip = cycle(rate=activity * pump * trapped * fuel,
                 per_cycle=[move(1, trapped, available), form(1, exposed),
                            move(1, fuel, spent), form(1, phosphate)], publish_extent=True)


active = cell.stock(cilium, "disc_abca4", U)
pe = cell.stock(cilium, "disc_lumenal_pe", U)
nrpe = cell.stock(cilium, "disc_lumenal_nrpe", U)
released = cell.stock(cilium, "disc_cytoplasmic_pe", U)
parts: tuple[Component, ...] = (
    DiscImport(pump=active, available=aldehyde, trapped=nrpe, lumen=pe, exposed=released,
               fuel=atp_c, spent=adp_c, phosphate=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional rod disc ABCA4 delivery."),
    degradation(active, 0.05 / T, source="Borrow 20 T RDH8 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, pe: 0 * U, nrpe: 0 * U, released: 0 * U}

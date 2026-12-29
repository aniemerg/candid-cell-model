"""Reversible lipid anchoring competes with SOS1 for inactive NRAS.

Every membrane NRAS including SHOC2-bound NRAS carries one palmitate.
The internal pool retains GDP and prenylation. Follow free palmitate,
palmitoyl-CoA and SHOC2 occupation after a pulse of active hydrolase.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_spred2 import gdp
from runs.contributions.l01_naa80 import coa
from runs.contributions.l03_bbox1 import acyl_c
from runs.contributions.l05_pnpla2 import palmitate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RasAnchor(Component):
    source = (
        "Q96GS6 RHEA:19233 PMID 26701913 NRAS palmitate pulse-chase "
        "and localization. PMID 16000296 human Golgi DHHC9-GCP16. "
        "Restrict to GDP cohort for this pulse without assigning nucleotide "
        "selectivity. Assume rapid return to Golgi and onward trafficking. "
        "Borrow unit SOS1 rate scale at unit inputs, SPRED2 access ceiling. "
        "Buffered water and protons."
    )
    hydrolase: Stock = reads_amount(U)
    transferase: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    fatty_acid: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(surface, capacity=limit * surface, grant=proportional)
    detach = cycle(rate=cleavage * hydrolase * surface,
                   per_cycle=[move(1, surface, internal), form(1, fatty_acid)], publish_extent=True)
    reattach = cycle(rate=transfer * transferase * internal * donor,
                     per_cycle=[move(1, internal, surface), move(1, donor, carrier)], publish_extent=True)


hydrolase, transferase, internal = (
    cell.stock(cytosol, name, U) for name in
    ("active_membrane_abhd17a", "golgi_zdhhc9_gcp16", "depalmitoylated_nras_gdp")
)
route = RasAnchor(hydrolase=hydrolase, transferase=transferase, surface=gdp, internal=internal,
                  fatty_acid=palmitate, donor=acyl_c, carrier=coa)
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (hydrolase, transferase) for part in (
        synthesis(enzyme, 0 * U / T, source="Optional membrane enzyme pulse."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T active lifetime as for SOS1."),
    )),
)
start: dict[Stock, Quantity] = {hydrolase: 0 * U, transferase: 0 * U, internal: 0 * U}

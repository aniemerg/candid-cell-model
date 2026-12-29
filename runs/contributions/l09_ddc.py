"""A conditional 5-HTP pulse supplies MAOA and cytosolic CO2.

P20711 row 199686 (ISS), UniProt P20711 reaction by similarity. PMID
2117047 directly reports 5-HTP decarboxylation and PLP dependence of
recombinant human enzyme in COS cells. Count competent PLP-loaded sites,
buffer protons and retain PLP. Ignore alternative substrates. Under
fixed input the DDC extent equals serotonin remaining plus downstream
MAOA deamination extent and counts CO2 added to the shared pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l10_maoa import serotonin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SerotoninFormation(Component):
    source = (
        "Assume dilute 5-HTP. Borrow l10_maoa oxidation scale and "
        "initial active site amount for matched throughput at unit "
        "substrates. No conversion of COS cell activity to cell time."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * precursor,
        per_cycle=[move(1, precursor, amine), form(1, carbon)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "plp_loaded_ddc_sites", U)
htp = cell.stock(cytosol, "5_hydroxy_l_tryptophan", U)
reaction = SerotoninFormation(enzyme=active, precursor=htp, amine=serotonin, carbon=gas)
supply = synthesis(active, 0.025 * U / T, source="Assume balanced PLP loading at 0.25 U.")
loss = degradation(active, 0.1 / T, source="Assume 10 T holoenzyme lifetime.")
parts: tuple[Component, ...] = (reaction, supply, loss)
# No new 5-HTP input in the reference scenario.
start: dict[Stock, Quantity] = {active: 0.25 * U, htp: 0 * U}

"""A finite recycling-endosome proton gradient drives sodium uptake.

Compare surface MCT1 transport and sodium pump demand during an acidic
endosome pulse. Count one released proton per captured sodium and the
converse on reversal. No calibration to pH or transferrin uptake.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import sodium_in
from runs.contributions.l11_nhe8 import GolgiProtonExchange
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EndosomalProtonExchange(GolgiProtonExchange):
    source = (
        "Q92581 RHEA:29419 PMID 15522866 organelle localization and "
        "PMID 24090639 recycling endosomes. Select sodium mode. Borrow "
        "NHE8 reversible 1:1 exchange with 1/T turnover, 13 U sodium "
        "and 1 U exchangeable proton scales and 1/T luminal Na access. "
        "The g suffix here indexes recycling endosome lumen. Treat "
        "preacidification as a finite input and omit ongoing pumping."
    )


carrier, sodium, protons = (
    cell.stock(cytosol, name, U) for name in
    ("recycling_endosome_active_nhe6", "recycling_endosome_sodium", "recycling_endosome_protons")
)
parts: tuple[Component, ...] = (
    EndosomalProtonExchange(carrier=carrier, na_c=sodium_in, na_g=sodium, h_c=h_in, h_g=protons),
    synthesis(carrier, 0 * U / T, source="Optional endosomal cohort."),
    degradation(carrier, 0.1 / T, source="Borrow NHE8 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, sodium: 0 * U, protons: 0 * U}

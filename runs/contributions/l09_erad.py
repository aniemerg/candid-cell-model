"""One cohort at the ER membrane boundary, indexed from the cytosolic face.

R03 CPX-26656 Description separates recruitment from commitment. Human
HRD1–SEL1L–XTP3B cryo-EM (overexpressed complex, doi:10.1038/s41467-025-61143-z)
supports trimmed glycan recognition by MRH1. Track only presented clients
bearing that determinant. The boundary stock counts membrane-associated
clients before extraction, never soluble cytosolic or bulk luminal protein.
No claim that all ER clients use this pathway.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.protein_turnover import degradation, synthesis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Commitment(Component):
    source = (
        "CPX-26656 GO:0061630, GO:0036503. Count assembled competent HRD1 "
        "complexes at the membrane. Free HRD1 undergoes replacement. "
        "Lump ubiquitination and extraction, assuming available ATP and "
        "ubiquitin. Low-load mass action with an assumed coefficient of "
        "1/(U T) gives one characteristic time T at 1 U active complex."
    )
    active: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
    extracted: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    commit = flow(source=presented, target=extracted,
                  rate=efficiency * active * presented, publish_total=True)


class Delivery(Component):
    source = (
        "CPX-9082 Description supports recognition of tagged proteins. "
        "Assume extracted clients are already eligible. Borrow the soluble "
        "cohort encounter coefficient (0.5 per U per T), pooling compatible "
        "proteasomes without inferring cap-specific abundance."
    )
    extracted: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    capture = cycle(rate=encounter * extracted * available,
                    per_cycle=[spend(1, extracted), spend(1, available), form(1, occupied)])


active = cell.stock(cytosol, "er_membrane_hrd1_complex", U)
presented = cell.stock(cytosol, "er_membrane_presented_clients", U)
extracted = cell.stock(cytosol, "extracted_erad_clients", U)
occupied = cell.stock(cytosol, "proteasome_erad", U)
products = cell.stock(cytosol, "erad_peptide_equivalents", U)
surveillance = Commitment(active=active, presented=presented, extracted=extracted)
delivery = Delivery(extracted=extracted, available=p.free, occupied=occupied)
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_erad")
parts: tuple[Component, ...] = (
    surveillance, delivery, processing,
    synthesis(active, 0.1 * U / T, source="Maintain previous free 1 U in absence of clients."),
    degradation(active, 0.1 / T, source="Borrow 10 T idle lifetime from DERL2."),
)
# Illustrative 1 U active complex and no pulse in the baseline.
start: dict[Stock, Quantity] = {
    active: 1 * U, presented: 0 * U, extracted: 0 * U, occupied: 0 * U, products: 0 * U,
}

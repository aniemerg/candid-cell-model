"""Compare VTI1B recruitment and IDS delivery after an acinar
secretion pulse at fixed STX7 and variable STX8. Count one of each
syntaxin through q, partners, competent and subsequent heterotypic
complexes. VAMP8 remains in the endosomal inventory after delivery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l09_stx7 import q, vamp8
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vamp8 import recycled
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SyntaxinSupply(Component):
    source = (
        "Q9UNK0 PMID 11101518 STX7-STX8-VTI1B-VAMP8 late endosomal "
        "fusion complex. Supply STX7:STX8 pairs to existing R-SNARE "
        "capture as a stoichiometric reservation. Assume a fraction "
        "of internalized acinar VAMP8 can reach these endosomes after "
        "PICALM release, without inferring that all granule VAMP8 "
        "normally follows this path. Set delivery to zero to exclude "
        "the connection. Use STX7 1 T encounter and 2 T transit. "
        "Hepatocyte 281000 copies (PMID 35579278 EV2 Tab3 row 10118) "
        "do not specify available acinar STX8 in U."
    )
    qa: Stock = reads_amount(U)
    qc: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    endosomal: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    reserve = cycle(rate=association * qa * qc,
                    per_cycle=[move(1, qa, pair), spend(1, qc)], publish_extent=True)
    allocate = flow(source=internal, target=endosomal, rate=delivery * internal, publish_total=True)


seven = cell.stock(cytosol, "endosomal_free_stx7", U)
eight = cell.stock(cytosol, "endosomal_free_stx8", U)
parts: tuple[Component, ...] = (
    SyntaxinSupply(qa=seven, qc=eight, pair=q, internal=recycled, endosomal=vamp8),
    Access(pool=eight).named("free_stx8_access"),
    synthesis(eight, 0 * U / T, source="Optional STX8 delivery alongside fixed STX7 pulse."),
    degradation(eight, 0.05 / T, source="Assume 20 T unpaired lifetime. Hepatocyte "
                "half-lives 70.949/68.731 h (PMID 29449567 Data 2 row 1858) lack T mapping."),
)
start: dict[Stock, Quantity] = {seven: 0 * U, eight: 0 * U}

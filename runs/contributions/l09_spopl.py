"""Reconstitute an optional endosome-associated EPS15 cohort.

R03 CPX-8917 inferred 2:2:2 assembly. doi:10.7554/eLife.13841 Figs 3–4,
human cell and biochemical evidence for SPOPL-dependent ubiquitination
and proteasomal EPS15 loss. Track only this degradative modification,
distinct from other EPS15 tags and from lysosomal disposal of cargo.
Represent the cytosolic face of endosomes, separate from nuclear SPOP.
"""

from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_spop as crl3, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


adaptor = cell.stock(cytosol, "available_spopl_dimers", U)
active = cell.stock(cytosol, "active_crl3_spopl", U)
client = cell.stock(cytosol, "endosomal_eps15", U)
tagged = cell.stock(cytosol, "tagged_eps15", U)
occupied = cell.stock(cytosol, "proteasome_eps15", U)
products = cell.stock(cytosol, "eps15_peptide_equivalents", U)
# Borrow the illustrative CRL3 commitment scale and pool dissociation
# from the endosome with cytosolic capture. No additional scaffold input.
assembly = crl3.Assembly(core=crl3.core_c, adaptor=adaptor, active=active).named("assemble_spopl")
tagging = crl3.Tagging(ligase=active, donor=donor, client=client, tagged=tagged).named("tag_eps15")
delivery = Delivery(extracted=tagged, available=p.free, occupied=occupied).named("deliver_eps15")
processing = p.Process(bound=occupied, free=p.free, products=products).named("process_eps15")
parts: tuple[Component, ...] = (
    assembly, tagging, delivery, processing,
    synthesis(adaptor, 0 * U / T, source="Optional adaptor pulse, no replacement."),
    degradation(active, 0.1 / T, source="Assume 10 T assembled lifetime as for KLHL5."),
)
# Add SPOPL to compare EPS15 remaining at fixed synthetic substrate load.
start: dict[Stock, Quantity] = {
    adaptor: 0 * U, active: 0 * U, client: 1 * U, tagged: 0 * U,
    occupied: 0 * U, products: 0 * U,
}

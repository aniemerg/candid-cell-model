"""Conditional post-EGF cohort on the cytosolic membrane face.
PMID 12593795, cell and reconstitution studies: phospho-SPRY2 binds
c-Cbl and undergoes ubiquitination and proteasomal degradation.
Exp Cell Res 2004 S0014482704003933 implicates pY1045 recognition
in EGFR lysosomal sorting. Start after phosphorylation and track
sorting commitment separately from internalization. No new receptor
synthesis during this pulse or constitutive conversion of EGFR mRNA
to an activated receptor.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CblRecognition(Recognition):
    source = (
        "Assume mutually exclusive direct recognition and equal effective "
        "affinities for the two phosphotyrosine clients. Borrow FEM1A "
        "unit encounter and donor transfer times of 1 T and 2 T escape. "
        "Count one precharged E2 package per client irrespective of tag "
        "topology. Only SPRY2 proceeds to the cytosolic proteasome."
    )


active, spry, receptor, occupied, engaged, tagged, sorted_cargo, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "active_c_cbl", "phosphotyrosine_spry2", "accessible_egfr_py1045",
        "c_cbl_spry2", "c_cbl_egfr", "ubiquitinated_spry2", "ubiquitinated_egfr",
        "proteasome_spry2", "spry2_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    CblRecognition(free=active, client=spry, complexed=occupied, donor=donor,
                   tagged=tagged).named("cbl_spry2"),
    CblRecognition(free=active, client=receptor, complexed=engaged, donor=donor,
                   tagged=sorted_cargo).named("cbl_egfr"),
    Access(pool=active).named("c_cbl_access"),
    Access(pool=occupied).named("c_cbl_spry2_access"),
    Access(pool=engaged).named("c_cbl_egfr_access"),
    synthesis(active, 0 * U / T, source="Optional signal-competent c-Cbl cohort."),
    degradation(active, 0.1 / T, source="Assume 10 T free lifetime as for Cbl-c."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_spry2"),
    Process(bound=busy, free=free, products=products).named("process_spry2"),
)
# Compare EGFR commitment at fixed c-Cbl with varying phospho-SPRY2.
# Both bound states count toward ligase. Include busy and products in SPRY2.
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    active, spry, receptor, occupied, engaged, tagged, sorted_cargo, busy, products,
)}

"""Q8NEE6, PMID 29348145 and PMC5836097. Human cell evidence
for SCF-FBXL13 recognition and proteolysis of CEP192. Restrict
the l12_cep295 input to susceptible CEP192 sets. Assume one
limiting CEP192 per set, available before wall conversion and
protected thereafter. Compare parental site creation and count
one CEP192 equivalent in each completed conversion, bound, tagged,
proteasome-associated or processed set.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_btrc import ScfAssembly, PerRecognition, core, donor
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_cep295 import pcm
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CepRecognition(PerRecognition):
    source = (
        "Assume centrosomal access of cytosolic SCF and one CEP192 per "
        "receptor. Borrow BTRC 1 T unit-input capture and transfer, "
        "2 T release and one charged package per commitment."
    )


adaptor, active, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_fbxl13", "active_scf_fbxl13", "scf_fbxl13_cep192",
        "tagged_cep192", "proteasome_cep192", "cep192_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ScfAssembly(core=core, receptor=adaptor, active=active).named("assemble_fbxl13"),
    synthesis(adaptor, 0 * U / T, source="Optional FBXL13 pulse."),
    degradation(active, 0.1 / T, source="Borrow BTRC 10 T assembled lifetime."),
    CepRecognition(ligase=active, client=pcm, bound=held, package=donor, tagged=tagged),
    Access(pool=pcm).named("cep192_access"),
    Access(pool=active).named("fbxl13_active_access"),
    Access(pool=held).named("fbxl13_held_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_cep192"),
    Process(bound=busy, free=free, products=products).named("process_cep192"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, active, held, tagged, busy, products)}

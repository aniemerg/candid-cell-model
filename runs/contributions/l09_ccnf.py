"""R-HSA-5696945. PMID 23486064 supports opposing SCF-cyclin F
and USP33 activities on human CP110. Select mobile CP110 before
CEP97 pairing. PMID 19363159 motivates an optional ubiquitinated
beta-arrestin2 pulse distinct from tagged ADRB2. Assume rapid access
of the cytosolic-facing USP33 pool to centrosomes, excluding ER-bound
enzyme. Compare receptor recycling and CP110 recapture at fixed USP33.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_cp110 import cp110
from runs.contributions.l11_adrb2_arrb import arrestin
from runs.contributions.l09_btrc import core, ScfAssembly, donor
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_usp33 import enzyme
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_erad import Delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l03_neurl4 import busy


receptor, active, tagged, ubi_arrb, bound, paired, packages, products = states = tuple(
    cell.stock(cytosol, key, U) for key in ("available_cyclin_f", "active_scf_ccnf", "ccnf_tagged_cp110", "tagged_mobile_arrb2", "usp33_ub_cp110", "usp33_ub_arrb2", "usp33_released_packages", "cp110_peptide_equivalents")
)
# Borrow SCF assembly and 1/(U² T) tagging as for FBXL7. For both
# USP33 clients borrow 1 T unit capture, 2 T escape and 1 T cleavage
# from USP21. One uncharged package per client, length unresolved.
parts: tuple[Component, ...] = (
    synthesis(receptor, 0 * U / T, source="Optional late cell-cycle pulse."),
    degradation(active, 0.1 / T, source="Borrow assembled FBXL7 lifetime."),
    ScfAssembly(core=core, receptor=receptor, active=active).named("assemble_ccnf"),
    Access(pool=active).named("assembled_ccnf_access"),
    Tagging(ligase=active, donor=donor, client=cp110, tagged=tagged).named("ccnf_tag_cp110"),
    Access(pool=tagged).named("tagged_cp110_access"),
    *(part for key, substrate, held, product in (
        ("cp110", tagged, bound, cp110), ("arrb2", ubi_arrb, paired, arrestin),
    ) for part in (
        Access(pool=held).named("usp33_held_" + key),
        Usp21Capture(inhibitor=enzyme, partner=substrate, bound=held).named("usp33_bind_" + key),
        Usp21Hydrolysis(occupied=held, enzyme=enzyme, site=product, returned=packages).named("usp33_edit_" + key),
    )),
    Delivery(extracted=tagged, available=free, occupied=busy).named("ccnf_deliver_cp110"),
    Process(bound=busy, free=free, products=products).named("ccnf_process_cp110"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

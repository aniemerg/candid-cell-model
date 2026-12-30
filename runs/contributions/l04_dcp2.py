"""Follow the decapping branch of the supplied surveillance cohort.

Q8IU60 GO:0140933 EXP 523747–48. Human DCP2 biochemical and cellular
work (PMC139098) motivates release of methyl-GDP and a monophosphate
RNA body. Hydrolysis uses buffered water, no extra nucleotide. Model
only capped, decay-committed messages routed to this branch. Skip any
additional deadenylation delay. Neither bulk RNA clearance nor DcpS
scavenger substrates are duplicated.

Use one XRN1 pool for exposed monophosphate bodies from decapping and
the ENDOV downstream fragment. Eligibility of the latter assumes no
blocking structure. Pool processive degradation to body equivalents,
not nucleotide counts. Use the shared bulk clearance scale (0.5/T at
unit enzyme), allowing twice that rate for the initial cap hydrolysis.
All enzyme rates and supplies synthetic.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs import delivery_sources
from runs import expression_sources
from runs.clearance_inventory import cap, dcp2, xrn1
from runs.contributions import l04_endov as endov, l04_smg1 as nmd
from runs.contributions import l05_dtd1 as products
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Decapping(Component):
    source = "Q8IU60. Assume active DCP2 includes required cofactors."
    enzyme: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    cap: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * capped,
        per_cycle=[spend(1, capped), form(1, body), form(1, cap)],
        publish_extent=True,
    )


class Exonuclease(Component):
    source = "XRN1 Q8IZH2. Assume equal affinity and competition for accessible 5-prime ends."
    enzyme: Stock = reads_amount(U)
    body: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    cut_body: Stock = reads_amount(U)
    epc: Stock = reads_amount(U)
    epc_done: Stock = reads_amount(U)
    vapa: Stock = reads_amount(U)
    vapa_done: Stock = reads_amount(U)
    aldh: Stock = reads_amount(U)
    lsm: Stock = reads_amount(U)
    done: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    are: Stock = reads_amount(U)
    are_done: Stock = reads_amount(U)
    cut_cleared: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    fragments: Stock = reads_amount(U)
    activity = parameter(0.5 / T, nonnegative=True)
    _common = activity * enzyme / (body + fragment + cut_body + are + aldh + vapa + epc + 1 * U)
    clear_epc = flow(source=epc, target=epc_done, rate=_common * epc, publish_total=True)
    clear_vapa = cycle(
        rate=_common * vapa,
        per_cycle=[spend(1, vapa), form(1, vapa_done), form(12, amp)],
        publish_extent=True,
    )
    clear_aldh = cycle(
        rate=_common * aldh,
        per_cycle=[spend(1, aldh), form(1, lsm), form(1, done), form(12, amp)],
        publish_extent=True,
    )
    digest = flow(source=body, target=cleared, rate=_common * body, publish_total=True)
    trim = flow(source=fragment, target=fragments, rate=_common * fragment, publish_total=True)
    clear_cut = flow(source=cut_body, target=cut_cleared, rate=_common * cut_body, publish_total=True)
    clear_are = flow(source=are, target=are_done, rate=_common * are, publish_total=True)


body = cell.stock(cytosol, "nmd_decapped_body", U)
cleared = cell.stock(cytosol, "nmd_cleared_bodies", U)
fragments = cell.stock(cytosol, "endov_cleared_downstream", U)
# Also receives the 5'-phosphate pieces of guide-directed AGO2 cuts (l04_risc_slicing).
smg6_body = cell.stock(cytosol, "smg6_downstream", U)
smg6_cleared = cell.stock(cytosol, "smg6_cleared_downstream", U)
are_body = cell.stock(cytosol, "are_decapped", U)
are_cleared = cell.stock(cytosol, "are_cleared", U)
decapping = Decapping(enzyme=dcp2, capped=nmd.committed, body=body, cap=cap)
lsm = cell.stock(cytosol, "available_lsm1_7", U)
aldh = cell.stock(cytosol, "lsm1_7_decapped_aldh2", U)
done = cell.stock(cytosol, "digested_aldh2_bodies", U)
vapa = cell.stock(cytosol, "decapped_vapa_a12", U)
vapa_done = cell.stock(cytosol, "cleared_vapa", U)
epc = cell.stock(cytosol, "decapped_epc2", U)
epc_done = cell.stock(cytosol, "cleared_epc2", U)
clearance = Exonuclease(epc=epc, epc_done=epc_done, vapa=vapa, vapa_done=vapa_done, aldh=aldh, lsm=lsm, done=done, amp=products.amp,
                        are=are_body, are_done=are_cleared,
                        cut_body=smg6_body, cut_cleared=smg6_cleared,
                        enzyme=xrn1, body=body, fragment=endov.right, cleared=cleared, fragments=fragments)
parts: tuple[Component, ...] = (
    # Existing EDC4 docking owns the free DCP2 limit. Message-specific
    # body capture also competes with turnover of free XRN1.
    Access(pool=xrn1).named("xrn1_free_access"),
    decapping, clearance,
    *(part for enzyme in (dcp2, xrn1) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume effective cytosolic enzyme supply."),
        degradation(enzyme, 0.1 / T, source="Assume slow replacement as for ENDOV."),
    )),
)
start: dict[Stock, Quantity] = {
    are_body: 0 * U, are_cleared: 0 * U,
    smg6_body: 0 * U, smg6_cleared: 0 * U,
    dcp2: 1 * U, xrn1: 1 * U, body: 0 * U, cap: 0 * U, cleared: 0 * U, fragments: 0 * U,
}


start.update({epc: 0 * U, epc_done: 0 * U, vapa: 0 * U, vapa_done: 0 * U, lsm: 1 * U, aldh: 0 * U, done: 0 * U})


# XRN1 (UniProt Q8IZH2) supplies the cytosol pool read by Exonuclease.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth_xrn1 = expression_sources.replace_supply(
    parts, "XRN1", xrn1, route="rapid", existing_message=True,
)
parts = expression_birth_xrn1.parts
start.update(expression_birth_xrn1.start)


# Human DCP2 (UniProtKB Q8IU60, GO:0005829 cytosol, TAS) supplies Decapping.
# Human DCP2 hydrolyzes capped mRNA. Consider an available cytoplasmic decapping site only
# under permissive cofactor availability. This would leave activating partners implicit. PMID
# 21070968, PMCID PMC139098.
# The supplied site assumes permissive activation partners as in the decapping reaction. Cap
# hydrolysis still requires a committed substrate. Assume one cytosolic maturation delay
# before use.
# Human Protein Atlas hepatocytes, ENSG00000172795, 12 nCPM. The optional HEPATOCYTE setting
# uses this relative RNA input.
# Assume a mean translation time of 420/400 T from the UniProt chain length. Select DCP2 in
# expression_sources.DETAILED to resolve a positive supply at its original nominal drive. A
# zero source retains an empty message cohort by default.
expression_birth = delivery_sources.replace_supply(
    parts, "DCP2", dcp2, location="cytosol", route="fold",
    resident=True, residues=420, ncpm=12.0, precursor=False,
)
parts = expression_birth.parts
start.update(expression_birth.start)

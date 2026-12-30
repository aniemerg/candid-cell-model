"""R-HSA-8850594. Follow an OST-B client through cytosolic deglycosylation.

Q96IV0, PMIDs 15215856, 16055502, 15358861, 26611529. Split a
tracked single-glycan ERAD cohort before presentation so the mixed
extracted-client inventory is never presumed glycosylated. Preserve
a parallel unresolved route. Account for HRD1 tagging and VCP
extraction before NGLY1 action, with other complex partners folded
into the active pool. Preserve the ubiquitin tag through delivery.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    proportional, reads_amount, share,
)
from runs import expression_sources
from runs.contributions.l02_ost import Trimming, edem, modified
from runs.contributions.l09_erad import active as hrd1, extracted
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_vcp import motor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeptideGlycanRelease(Component):
    source = (
        "doi:10.1021/acscentsci.7b00224 Fig 2A. Resolve conversion "
        "of one Asn to Asp and glycosylamine release. Lump its subsequent "
        "hydrolysis to free glycan and ammonium. Water buffered. "
        "Assume one competent cytosolic unit per U, 1 T reaction "
        "at unit available enzyme and 1 T amine hydrolysis. Share "
        "initial ER glycoprotein over two trimming routes."
    )
    initial: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    amine: Stock = reads_amount(U)
    glycan: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(initial, capacity=limit * initial, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    deglycosylate = cycle(rate=activity * enzyme * substrate,
                          per_cycle=[move(1, substrate, protein), form(1, amine)], publish_extent=True)
    hydrolyze = cycle(rate=hydrolysis * amine,
                      per_cycle=[move(1, amine, glycan), form(1, nitrogen)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_ngly1", U)
presented, tagged, held, unfolded, amine, free_glycan = states = tuple(
    cell.stock(cytosol, "ngly1_" + label, U)
    for label in ("er_presented", "er_tagged", "vcp_bound", "extracted_glycoprotein",
                  "glycosylamine", "free_high_mannose_gn2")
)
route = PeptideGlycanRelease(initial=modified, substrate=unfolded, enzyme=active,
                             protein=extracted, amine=amine, glycan=free_glycan, nitrogen=ammonium)
parts: tuple[Component, ...] = (
    Trimming(machinery=edem, client=modified, eligible=presented).named("trim_ngly1_cohort"),
    Tagging(ligase=hrd1, donor=donor, client=presented, tagged=tagged).named("hrd1_ngly1_cohort"),
    ExtractionQueue(available=motor, tagged=tagged, engaged=held, extracted=unfolded,
                    atp=atp_c, adp=adp_c).named("extract_ngly1_cohort"),
    route,
    synthesis(active, 0.1 * U / T, source="Assume unit active supply including partner recruitment."),
    degradation(active, 0.1 / T, source="Borrow VCP 10 T residence."),
)
# At fixed OST-B input vary NGLY1 and compare proteasome delivery.
# Add held to motor totals. Tagged through unfolded retain one glycan.
# Amine plus free GN2 equals deglycosylation extent before downstream use.
start: dict[Stock, Quantity] = {active: 1 * U, **{s: 0 * U for s in states}}


# NGLY1 (UniProt Q96IV0, GO:0000224) supplies the cytosol pool read by PeptideGlycanRelease.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "NGLY1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

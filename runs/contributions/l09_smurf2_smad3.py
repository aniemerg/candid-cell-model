"""One ubiquitin on SMAD3 keeps it out of the SMAD4 trimer.

R-HSA-2179276 (Reactome release 99, Downregulation of SMAD2/3:SMAD4
transcriptional activity): SMURF2 monoubiquitinates SMAD3, citing PMID
22045334 (Tang et al. 2011), where the single ubiquitin on SMAD3 blocks its
association with SMAD4 rather than sending it to the proteasome, and losing
it restores the complex.

l07_smad7_pai phosphorylates SMAD3 twice at the receptor and lets two
dual-phosphorylated chains and one SMAD4 form the trimer that reaches the
PAI-1 promoter. Add the brake: a SMURF2 cohort moves one charged UBE2D
package of l09_uba1 onto the dual-phosphorylated factor, and that form does
not enter the trimer. A slow lumped removal returns it and sends the
ubiquitin to the free pool of l09_uba6.

So SMURF2 amount now sets how much competent SMAD3 the trimer sees, and less
trimer means less PAI-1 transcription, while the tagging competes with the
other clients for charged E2. The cohort starts at zero, so the default cell
is unchanged.

No proteasomal fate is added, which is the point of the cited work: the mark
is a binding block. No deubiquitinase is named, so the removal is an
effective step. The two SMAD3 chains of the trimer are tagged separately
here, since the cell counts the factor and not the pair. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_smad7_pai import dual
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged
from runs.contributions.l09_uba6 import ubiquitin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BindingBlock(Component):
    source = (
        "R-HSA-2179276 with PMID 22045334 for the single ubiquitin and the "
        "lost SMAD4 binding. No rate is reported. Borrow 1/(U T) transfer at "
        "unit charged donor from the other single-ubiquitin routes of this "
        "cell, and assume a 10 T mark lifetime, so the block lasts far "
        "longer than the 2 T trimer dwell of l07_smad7_pai. The ligase is "
        "read and retained."
    )
    ligase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    removal = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=transfer * ligase * factor * donor / (1 * U),
                 per_cycle=[move(1, factor, marked), move(1, donor, discharged)],
                 publish_extent=True)
    erase = cycle(rate=removal * marked,
                  per_cycle=[move(1, marked, factor), form(1, ub)], publish_extent=True)


ligase = cell.stock(cytosol, "available_smurf2", U)
marked = cell.stock(cytosol, "monoub_smad3_dual_p", U)
# The dual-phosphorylated factor keeps its declaration, start and policy in
# l07_smad7_pai, and the donor, the discharged E2 and free ubiquitin theirs.
parts: tuple[Component, ...] = (
    BindingBlock(ligase=ligase, factor=dual, donor=charged, discharged=e2, marked=marked,
                 ub=ubiquitin).named("l09_smurf2_marks_smad3"),
    Access(pool=ligase).named("l09_available_smurf2_access"),
    Access(pool=marked).named("l09_monoub_smad3_access"),
    synthesis(ligase, 0 * U / T, source="Optional cytosolic SMURF2 cohort."),
    degradation(ligase, 0.1 / T, source="Borrow the 10 T free ligase lifetime of this cell."),
)
# Each marked unit counts one SMAD3 with its two phosphates and its one
# ubiquitin, which returns to the free pool when the mark is removed.
start: dict[Stock, Quantity] = {ligase: 0 * U, marked: 0 * U}

"""UPM-Q8ND76. CDK14 marks its own cyclin Y for destruction.

PMID 24794231 (Li et al. 2014, human cyclin Y, abstract read): CDK14
phosphorylates CCNY on Ser71 and Ser73, which makes a phosphodegron
for an SCF complex. Loss of CDK14 or CUL1 raises CCNY, and alanine at
both sites stabilizes CCNY and raises CCNY-CDK14 activity on LRP6.

l06_cdk14 pairs CCNY with CDK14 and only dissociates it again. Here
the pair can also spend two ATP on its own cyclin. The marked cyclin
leaves CDK14 and is either dephosphorylated back to the fresh pool or
tagged and digested by the shared proteasome. LRP6 priming then fades
as CCNY runs down, and CDK16 in l04_ccny, which needs the same fresh
CCNY, loses supply too. Set mark to zero for the S71A/S73A case.
Compare LRP6 priming and CDK16 assembly. Count CCNY across fresh,
paired, primed, marked, tagged, bound and digested. CDK14 starts at
zero, so the default cell is unchanged. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_sugt1_mis12 import DsnTagging
from runs.contributions.l04_ccny import cyclin
from runs.contributions.l06_cdk14 import active as pair, free as cdk14
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fbxo17 import core
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CyclinSelfMark(Component):
    source = (
        "PMID 24794231 for the sites and direction, no rate read. Assume "
        "0.25/(U T) marking with both phosphates in one step, half the "
        "0.5/T pair dissociation of l06_cdk14, and rapid loss of marked "
        "cyclin from CDK14. Assume 0.1/T removal by excess phosphatase. "
        "Water buffered."
    )
    pair: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    marking = parameter(0.25 / (U * T), nonnegative=True)
    erasure = parameter(0.1 / T, nonnegative=True)
    mark = cycle(rate=marking * pair * atp,
                 per_cycle=[move(1, pair, marked), form(1, kinase), move(2, atp, adp)],
                 publish_extent=True)
    erase = cycle(rate=erasure * marked, per_cycle=[move(1, marked, fresh), form(2, pi)])


class CyclinYTagging(DsnTagging):
    source = (
        "PMID 24794231 requires CUL1. The F-box protein is not named in "
        "the abstract, so its abundance is absorbed in the effective "
        "0.2/(U U T) transfer that l02_sugt1_mis12 reads from the "
        "cytosolic SCF core. The core is retained."
    )


marked, tagged, busy, retired = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ccny_ps71_ps73", "tagged_phospho_ccny", "proteasome_ccny", "ccny_peptide_equivalents",
))
parts: tuple[Component, ...] = (
    CyclinSelfMark(pair=pair, kinase=cdk14, marked=marked, fresh=cyclin, atp=atp_c, adp=adp_c,
                   pi=phosphate_c).named("l09_cdk14_marks_ccny"),
    CyclinYTagging(ligase=core, donor=donor, client=marked, tagged=tagged).named("l09_scf_ccny_tag"),
    Access(pool=marked).named("l09_marked_ccny_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_ccny"),
    Process(bound=busy, free=free, products=retired).named("l09_process_ccny"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

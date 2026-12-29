"""UPM-Q6PI48. DARS2 precursor: import and dimerize, or SCF-FBXO24 and the proteasome.

UniProt Q6PI48 PTM and subunit notes (PMID 39039092, human cells):
DARS2 binds FBXO24 and is ubiquitinated by the SCF-FBXO24 ligase,
leading to proteasomal degradation. Acetylation protects it. The
proteasome is cytosolic and mature DARS2 is in the matrix, so the
chain exposed to this ligase is taken to be the precursor before
import. That placement is an inference, not stated in the entry.

l04_dars2 supplied finished matrix dimers directly. Here that one
supply moves to a cytosolic precursor. It crosses TOM, TIM23 and the
PAM motor and is cleaved by MPP through the shared matrix_delivery
route of l03_tfam_import. Two mature chains then close the active
dimer of PMID 15779907 that charges tRNA-Asp. A precursor tagged by
SCF-FBXO24 goes to the shared proteasome of l09_turnover instead.

Another component sees active DARS2, and with it Asp-tRNA-Asp for
matrix translation, depend on entry sites, TIM23 slots, the motor
and MPP, and fall as the ligase rises. FBXO24 is tissue-restricted,
so the ligase is an optional pulse that starts at zero and the
default cell loses no precursor to it. The protecting acetylation
has no identified writer here and is not resolved: unknown, not
zero. Precursor made equals chains in import, free matrix chains,
twice the dimers formed, and tagged, proteasome-bound and digested
chains. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l09_turnover as p
from runs.contributions.l03_tfam_import import matrix_delivery
from runs.contributions.l04_dars2 import active, loss
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DimerClosure(Component):
    source = (
        "PMID 15779907 active homodimer. Two mature chains per dimer. "
        "Assume 1/(U T) joining and no dissociation; neither is "
        "measured."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    joining = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=joining * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer)], publish_extent=True)


class PrecursorTagging(Component):
    source = (
        "PMID 39039092, qualitative. No rate is taken from it. Assume "
        "0.5/T at unit ligase, unit donor package and dilute precursor "
        "with a 1 U midpoint, the l09_ubr4 commitment scale. One donor "
        "package per chain undercounts chain length. Ligase retained."
    )
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    commitment = parameter(0.5 / (U * T), nonnegative=True)
    commit = cycle(
        rate=commitment * ligase * package * client / (1 * U + client),
        per_cycle=[spend(1, client), spend(1, package), form(1, tagged)],
        publish_extent=True,
    )


precursor = cell.stock(cytosol, "dars2_precursor", U)
chain = cell.stock(matrix, "free_mature_dars2", U)
ligase = cell.stock(cytosol, "active_scf_fbxo24", U)
tagged = cell.stock(cytosol, "fbxo24_tagged_dars2_precursor", U)
occupied = cell.stock(cytosol, "proteasome_dars2_precursor", U)
products = cell.stock(cytosol, "dars2_precursor_peptides", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start = matrix_delivery("dars2", precursor, chain)
parts += (
    synthesis(
        precursor, loss * (1.0259 * U),
        source=(
            "The one supply of DARS2, moved here from l04_dars2. "
            "Balances 0.5 U of dimer, two chains each, plus the "
            "0.0259 U free matrix chain pool at the measured loss. "
            "Effective; no Translation makes DARS2."
        ),
    ),
    p.Access(pool=precursor).named("l03_dars2_precursor_access"),
    DimerClosure(chain=chain, dimer=active).named("l03_dars2_dimer_closure"),
    p.Access(pool=chain).named("l03_free_mature_dars2_access"),
    degradation(chain, loss, source="Measured hepatocyte half-life, PMID 29449567 row 1131, as for the dimer."),
    PrecursorTagging(ligase=ligase, package=donor, client=precursor,
                     tagged=tagged).named("l03_fbxo24_dars2_precursor_tagging"),
    Delivery(extracted=tagged, available=p.free, occupied=occupied).named("l03_deliver_dars2_precursor"),
    p.Process(bound=occupied, free=p.free, products=products).named("l03_process_dars2_precursor"),
    synthesis(ligase, 0 * U / T, source="Optional SCF-FBXO24 pulse. Tissue-restricted F-box protein."),
    degradation(ligase, 0.05 / T, source="Assumed 20 T lifetime of the assembled ligase."),
)
# Free matrix chains rest where joining 0.0259**2 equals dimer loss.
# Illustrative: pulse 1 U ligase and compare Asp-tRNA-Asp and matrix
# elongation with the default cell.
start.update({
    precursor: 0.0014 * U, chain: 0.0259 * U, ligase: 0 * U,
    tagged: 0 * U, occupied: 0 * U, products: 0 * U,
})

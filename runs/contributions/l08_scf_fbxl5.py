"""R-HSA-5691167. SKP1-FBXL5 joins a free CUL1-RBX1 core.

PMID 19762596 (Vashisht 2009) and 19762597 (Salahudeen 2009), human
cells: a SKP1-CUL1-FBXL5 ligase promotes iron-dependent loss of
IRP2. FBXL5 itself accumulates when iron and oxygen are replete and
is degraded on iron depletion through its hemerythrin domain.

l06_fbxl5_ireb2 starts from a preassembled SCF-FBXL5 pulse. Build
that complex here from parts. One SKP1-FBXL5 adaptor module takes
one cytosolic CUL1-RBX1 core of l09_cand1_cyt and yields an
unneddylated SCF. The core is the contested partner. CAND1 and
SKP1-FBXL14 bind the same free cores, so more FBXL5 module leaves
fewer cores for them, and CAND1 or FBXL14 supply limits how much
IRP2 ligase can form.

R-HSA-5691176. NEDD8 then joins CUL1 in the assembled SCF. PMID
10597293 (Hori 1999): human CUL1 is modified by NEDD8 in
reticulocyte lysate. One charged UBE2M of l09_ube2m hands one NEDD8
to the unneddylated SCF and leaves as free UBE2M. The product is
the empty-site SCF that l06_fbxl5_ireb2 starts from, so that
cohort is now read as neddylated. Charged UBE2M is the limiting
free partner. The CUL3, CUL2 and SCF-FBXL14 routes draw the same
donor, so IRP2 ligase formation and their activation trade off.
COP9 of l11_ston2_csn removes NEDD8 from the empty-site SCF and
returns it to the free NEDD8 of l09_senp8.

Iron acts twice. The labile iron of l09_ferritin slows loss of the
unassembled module here, and in l06_fbxl5_ireb2 it loads the diiron
site that makes the neddylated ligase competent. Only the
unneddylated SCF dissociates. Neddylated, iron-loaded and
IRP2-bound ligases keep their core.

SKP1 and FBXL5 enter as one preformed module. DCN1 family
cofactors and RBX1 positioning are absorbed in the transfer
coefficient. Oxygen is taken as replete. Module supply is an
optional input, zero by default. Zero is a default, not a
measurement.

Compare IRP2 clearance, SCF-FBXL14 amount and charged UBE2M at
equal cores across FBXL5 module supply and labile iron. Count the
module in free, unneddylated, COP9-held, empty-site, iron-loaded
and IRP2-bound ligase. NEDD8 is in the last four. Implemented, not
exercised.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, cycle, external, flow, move, parameter, reads_amount
from cellmodel.expr import Parameter
from runs.contributions.l06_fbxl5_ireb2 import apo as empty_scf
from runs.contributions.l09_cand1_cyt import core
from runs.contributions.l09_cops5 import CullinRecovery
from runs.contributions.l09_ferritin import iron
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2m import free as free_e2, loaded as charged_e2
from runs.contributions.l11_ston2_csn import csn, mature
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Degradation, synthesis


class AdaptorDocking(InhibitorBinding):
    source = (
        "PMID 19762596 and 19762597 for the complex. One module per "
        "core. Borrow the 1/(U T) association and 0.5/T dissociation "
        "used for SKP1-FBXL14 on the same core in l09_cand1_cyt, so "
        "the two adaptors compete on equal terms. No affinity measured "
        "for FBXL5 is transferred."
    )


class Nedd8Transfer(Component):
    source = (
        "PMID 10597293 for NEDD8 on human CUL1. No rate measured. "
        "Borrow the 1/(U T) per-site transfer from charged UBE2M "
        "used for CUL3 in l09_ube2m. One NEDD8 per CUL1. The E2 is "
        "returned uncharged. RBX1 in the core is the catalyst and "
        "stays in the product."
    )
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    conjugate = cycle(rate=transfer * donor * unmodified,
                      per_cycle=[move(1, unmodified, modified), move(1, donor, spent)],
                      publish_extent=True)


class ScfFbxl5Recovery(CullinRecovery):
    source = (
        "Borrow the CUL5 COP9 encounter 1/(U T) and 1/T hydrolysis "
        "plus release. Assume COP9 reaches only the empty-site SCF, "
        "so iron loading and IRP2 protect the modification. That "
        "protection is an assumption patterned on substrate-bound "
        "cullin ligases, not a measurement for FBXL5. Water buffered."
    )


class IronSparedLoss(Degradation):
    source = (
        "PMID 19762596 and 19762597, direction measured in human "
        "cells. Sizes assumed: 0.5/T loss of the unassembled module "
        "without iron, slowed in proportion to labile iron with a "
        "1 U load midpoint, so 1 U iron doubles the lifetime. Assume "
        "assembled ligase is not lost by this route. Oxygen replete. "
        "The rate absorbs the ligase that removes iron-free FBXL5."
    )
    protein: Stock = reads_amount(U)
    metal: Stock = reads_amount(U)
    rate: Parameter = parameter(0.5 / T, nonnegative=True)
    midpoint: Parameter = parameter(1 * U, within=(0.001, 1000))
    degrade: Flow = flow(source=protein, target=external("protein_fragments"),
                         rate=rate * protein * midpoint / (midpoint + metal), publish_total=True)


module = cell.stock(cytosol, "skp1_fbxl5", U)
unmodified = cell.stock(cytosol, "unneddylated_scf_fbxl5", U)
held = cell.stock(cytosol, "cop9_nedd8_scf_fbxl5", U)
parts: tuple[Component, ...] = (
    AdaptorDocking(inhibitor=module, partner=core, bound=unmodified).named("l08_scf_fbxl5_assembly"),
    Nedd8Transfer(donor=charged_e2, spent=free_e2, unmodified=unmodified,
                  modified=empty_scf).named("l08_scf_fbxl5_neddylation"),
    ScfFbxl5Recovery(enzyme=csn, substrate=empty_scf, bound=held, recovered=unmodified,
                     modifier=mature).named("l08_scf_fbxl5_deneddylation"),
    Access(pool=module).named("l08_skp1_fbxl5_access"),
    Access(pool=unmodified).named("l08_unneddylated_scf_fbxl5_access"),
    synthesis(module, 0 * U / T, source="Optional SKP1-FBXL5 module supply. Zero is a default."),
    IronSparedLoss(protein=module, metal=iron).named("degradation_" + module.key.replace(".", "_")),
)
start: dict[Stock, Quantity] = {module: 0 * U, unmodified: 0 * U, held: 0 * U}

"""R-HSA-5691167. SKP1-FBXL5 joins a free CUL1-RBX1 core.

PMID 19762596 (Vashisht 2009) and 19762597 (Salahudeen 2009), human
cells: a SKP1-CUL1-FBXL5 ligase promotes iron-dependent loss of
IRP2. FBXL5 itself accumulates when iron and oxygen are replete and
is degraded on iron depletion through its hemerythrin domain.

l06_fbxl5_ireb2 starts from a preassembled SCF-FBXL5 pulse. Build
that complex here from parts. One SKP1-FBXL5 adaptor module takes
one cytosolic CUL1-RBX1 core of l09_cand1_cyt and yields the SCF
with an empty diiron site, the entry state of l06_fbxl5_ireb2. The
core is the contested partner. CAND1 and SKP1-FBXL14 bind the same
free cores, so more FBXL5 module leaves fewer cores for them, and
CAND1 or FBXL14 supply limits how much IRP2 ligase can form.

Iron acts twice. The labile iron of l09_ferritin slows loss of the
unassembled module here, and in l06_fbxl5_ireb2 it loads the diiron
site that makes the assembled ligase competent. Only the empty-site
SCF dissociates. Iron-loaded and IRP2-bound ligases keep their core.

SKP1 and FBXL5 enter as one preformed module. Neddylation of CUL1
is not resolved for this cohort, as in its owner. Oxygen is taken
as replete. Module supply is an optional input, zero by default.
Zero is a default, not a measurement.

Compare IRP2 clearance and SCF-FBXL14 amount at equal cores across
FBXL5 module supply and labile iron. Count the module in free,
empty-site, iron-loaded and IRP2-bound ligase. Implemented, not
exercised.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, external, flow, parameter, reads_amount
from cellmodel.expr import Parameter
from runs.contributions.l06_fbxl5_ireb2 import apo as empty_scf
from runs.contributions.l09_cand1_cyt import core
from runs.contributions.l09_ferritin import iron
from runs.contributions.l09_turnover import Access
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
parts: tuple[Component, ...] = (
    AdaptorDocking(inhibitor=module, partner=core, bound=empty_scf).named("l08_scf_fbxl5_assembly"),
    Access(pool=module).named("l08_skp1_fbxl5_access"),
    synthesis(module, 0 * U / T, source="Optional SKP1-FBXL5 module supply. Zero is a default."),
    IronSparedLoss(protein=module, metal=iron).named("degradation_" + module.key.replace(".", "_")),
)
start: dict[Stock, Quantity] = {module: 0 * U}

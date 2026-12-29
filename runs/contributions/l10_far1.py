"""MAR00703 RHEA:36316 PMID 15220348. Compare AGPS ether output at
fixed matrix ester and varying plasmenyl PE. Track the C16 chain from
the CPT1-accessible donor to alcohol and ether. Each alcohol releases
one cytosolic CoA and oxidizes two cytosolic NADPH. The ester chain
displaced by AGPS is an independent C16 group.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from cellmodel.expr import Parameter
from runs.contributions.l01_lpeat2 import product
from runs.contributions.l03_bbox1 import acyl_c, cyt_coa
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l05_txnrd1 import nadph, nadp
from runs.contributions.l11_agps import alcohol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Degradation, synthesis


class FattyAlcohol(Component):
    source = (
        "NCBI Gene 84188 supports outward-facing peroxisomal FAR1. "
        "Assume rapid alcohol passage into AGPS reach and buffered H+. "
        "Use dilute donor dependence and two independent NADPH binding "
        "factors with assumed unit midpoint. Scale to 1 U/T at unit "
        "inputs as for AGPS. No free aldehyde release."
    )
    sites: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    activity = parameter(4 / (U * T), nonnegative=True)
    _fraction = donor / (1 * U + donor)
    reduce = cycle(rate=activity * sites * ester * _fraction * _fraction,
                   per_cycle=[move(1, ester, free), move(2, donor, oxidized),
                              # One acyl group leaves the thioester as alcohol.
                              form(1, alcohol)], publish_extent=True)


class FeedbackLoss(Degradation):
    source = (
        "PMID 20071337 mammalian cell plasmalogen-dependent FAR1 degradation. "
        "Use ER oleoyl plasmenyl PE as proxy for sensed cellular abundance, "
        "fast redistribution assumed. Borrow AGPS basal 20 T lifetime. "
        "Assume twofold maximum acceleration with midpoint 1 U."
    )
    protein: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    rate: Parameter = parameter(0.05 / T, nonnegative=True)
    degrade: Flow = flow(source=protein, target=external("protein_fragments"),
                         rate=rate * protein * (1 + signal / (1 * U + signal)), publish_total=True)


active = cell.stock(peroxisome, "outer_face_far1", U)
parts: tuple[Component, ...] = (
    FattyAlcohol(sites=active, ester=acyl_c, free=cyt_coa, donor=nadph, oxidized=nadp, alcohol=alcohol),
    synthesis(active, 0.05 * U / T, source="Balance unit insertion at basal loss."),
    FeedbackLoss(protein=active, signal=product),
)
start: dict[Stock, Quantity] = {active: 1 * U}

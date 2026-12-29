"""Q96MG8. PMID 40975169, human complexes, native mass spectrometry
and cryo-EM. Require AdoMet for isoAsp recognition. No methyl transfer,
ubiquitin commitment or irreversible loss inferred from binding alone.
Count one SAM in each primed or occupied complex. Add occupied to
l02_pcmt1 lesion equivalents. Bound sites cannot enter repair.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_pcmt1 import lesion, sam
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2f import active as core
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SamCapture(InhibitorBinding):
    source = (
        "Assume rapid SAM exchange with nucleus as for PCMT1. Assume "
        "1/(U T) binding as for Elongin, 0.25 T at 4 U SAM. Assume "
        "2 T residence as for Elongin and one SAM per assembled unit."
    )


class DamageCapture(InhibitorBinding):
    source = (
        "One accessible lesion per prepared reader. Borrow Elongin "
        "1/(U T) encounter and 0.5/T release. Retain bound SAM until "
        "the site clears. Exclude repaired Asp and repair intermediate."
    )


adaptor, module, ligase, primed, occupied = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_pcmtd1", "pcmtd1_elob_eloc", "crl5_pcmtd1",
        "crl5_pcmtd1_sam", "crl5_pcmtd1_sam_isoasp",
    )
)
# Assume one ELOB-ELOC and one available neddylated CUL5-RBX2
# per recognition unit. Assembly rates borrowed from ASB9.
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("pcmtd1_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("pcmtd1_cul5"),
    SamCapture(inhibitor=ligase, partner=sam, bound=primed).named("pcmtd1_sam"),
    DamageCapture(inhibitor=primed, partner=lesion, bound=occupied).named("pcmtd1_lesion"),
    *(Access(pool=s).named("pcmtd1_" + key + "_access") for s, key in (
        (adaptor, "free"), (module, "bc"), (ligase, "assembled"), (primed, "sam"), (lesion, "client"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional accessible PCMTD1 pulse."),
    degradation(adaptor, 0.1 / T, source="Borrow ASB9 10 T free lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

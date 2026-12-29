"""Q6NXG1. Human cell studies in PMID 19285943 support ESRP1/2
selection of epithelial FGFR2 IIIb versus IIIc. R-HSA-6803527.
Allow either ESRP paralog to occupy the same responsive site.
Compare single and mixed paralog pulses at fixed total input.
Keep basal splicing machinery buffered. Capture commits to IIIb. The alternative skips
IIIb and includes IIIc. Other isoforms and protein fates unresolved.

Compare equal precursor inputs with 0 and 1 U ESRP1 for cytosolic
IIIb delivery and transient TAP availability. Each commitment reserves
one factor until resolution, each exported transcript reserves one
TAP pair in transit. Neither template is counted twice.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_srrm4 as splice, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Fgfr2Choice(splice.NeuralChoice):
    source = "Assume 1 T unassisted IIIc selection, 1 T ESRP1 capture at unit input and 1 T resolution."


precursor, free, bound, iiib, iiic, loaded_b, loaded_c = (
    cell.stock(nucleus, name, U) for name in (
        "fgfr2_precursor", "free_esrp1", "esrp1_fgfr2", "fgfr2_iiib", "fgfr2_iiic",
        "tap_fgfr2_iiib", "tap_fgfr2_iiic",
    )
)
message_b, message_c, inactive, inactive_c = (
    cell.stock(cytosol, name, U) for name in ("fgfr2_iiib_message", "fgfr2_iiic_message", "fgfr2_iiib_inactive", "fgfr2_iiic_inactive")
)
parts: tuple[Component, ...] = (
    splice.Access(pool=precursor).named("fgfr2_choice_access"),
    splice.Access(pool=free).named("esrp1_access"),
    synthesis(free, 0 * U / T, source="Optional epithelial context."),
    degradation(free, 0.05 / T, source="Assume 20 T free lifetime as for hnRNP L."),
    Fgfr2Choice(precursor=precursor, factor=free, bound=bound, included=iiib, skipped=iiic),
    splice.export.HostDelivery(nuclear=iiib, receptor=splice.export.tap.pair,
                               loaded=loaded_b, message=message_b).named("fgfr2_iiib_export"),
    splice.export.HostDelivery(nuclear=iiic, receptor=splice.export.tap.pair,
                               loaded=loaded_c, message=message_c).named("fgfr2_iiic_export"),
    # Match assumed 0.25/T template loss and 0.5/T clearance.
    tr.MessageDecay(message=message_b, inactive=inactive).named("fgfr2_iiib_decay"),
    tr.MessageDecay(message=message_c, inactive=inactive_c).named("fgfr2_iiic_decay"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    precursor, free, bound, iiib, iiic, loaded_b, loaded_c, message_b, message_c, inactive, inactive_c,
)}


# Match ESRP1 kinetics in the absence of comparative binding constants.
# Reuse the committed path alone so the IIIc hazard remains single.
from runs.contributions.l04_srrm1 import Coactivation

free2 = cell.stock(nucleus, "free_esrp2", U)
bound2 = cell.stock(nucleus, "esrp2_fgfr2", U)
parts += (
    splice.Access(pool=free2).named("esrp2_access"),
    synthesis(free2, 0 * U / T, source="Optional epithelial ESRP2 input."),
    degradation(free2, 0.05 / T, source="Assume 20 T free lifetime as for ESRP1."),
    Coactivation(free=free2, pending=precursor, bound=bound2, ready=iiib,
                 capture=1 / (U * T), release=1 / T).named("fgfr2_esrp2"),
)
start.update({free2: 0 * U, bound2: 0 * U})

"""R-HSA-1912364 and PMID 20080834 support the NOTCH4 target
relationship. Transfer only 3' UTR recognition to a conditional
message pulse. No joint tissue expression with promoter-specific
SIRT6 inferred. Borrow 1 T maturation and export from NOTCH1.
One TNRC6C and loaded AGO2 per blocked message. Vary guide and
compare free ribosome demand, MeCP2 translation and NOTCH4 chains
before processing. Count mature, free, held and shortened RNA,
including cumulative clearance. Assume ER delivery on completion.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l06_mir132 as risc, translation as tr
from runs.contributions.l05_sirt6 import precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class TranscriptArrival(Component):
    source = __doc__
    primary: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    process = flow(source=primary, target=mature, rate=transit * primary)
    export = flow(source=mature, target=message, rate=transit * mature, publish_total=True)


class NotchFourCapture(risc.Mecp2Target):
    source = "Assume miR-132 capture and escape scales, 1/T at unit amounts."


mature = cell.stock(nucleus, "notch4_mature", U)
guide, loaded, bound, message, inactive, engaged, protein = (
    cell.stock(cytosol, name, U) for name in (
        "mir181c", "ago2_mir181c", "notch4_mir181c_ago2_tnrc6c", "notch4_mrna",
        "inactive_notch4_mrna", "notch4_ribosomes", "notch4_er_precursor",
    )
)
parts: tuple[Component, ...] = (
    TranscriptArrival(primary=precursor, mature=mature, message=message),
    Access(pool=loaded).named("mir181c_loaded_access"),
    Access(pool=message).named("notch4_template_access"),
    NotchFourCapture(guide=guide, ago2=risc.ago.ago2, loaded=loaded,
                     effector=risc.effector, message=message, bound=bound),
    tr.MessageDecay(message=message, inactive=inactive).named("notch4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("notch4_translation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mature, guide, loaded, bound, message, inactive, engaged, protein)}

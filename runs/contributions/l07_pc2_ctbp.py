"""PC2 competes with nuclear exit of newly imported CtBP1.

R-HSA-3108209, PMID 12679040. Use the same PC2-containing PRC1 as
FLASH. PMID 12769861 reports nuclear localization sensitivity at K428
without comparable loss of repressor contact. Model a conditional
first-pass cohort with one exposed site per CtBP1 unit. Capture
competes with exit before stable nuclear residence. Tagged products
join the existing promoter-competent pool without a binding-rate change.
No equivalent transfer to CtBP2. No requirement for this route in
preexisting nuclear CtBP1.

Move 0.5 U from competent CtBP1 into mobile at fixed ZEB1 and compare
equal PC2 with and without charged UBC9. Follow FLASH capture, stable
CtBP1 entry and CDH1 promoter occupancy. Count exported, held and
mobile units with all preexisting CtBP1 states. Each successful extent
delivers one SUMO1 into the retained cohort. Track tags by extent only
after merger, including any subsequently lost in bulk protein turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_prc7546 import active
from runs.contributions.l07_ctbp import ctbp1
from runs.contributions.l07_flash import FlashConjugation
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_arf import charged, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class CtBPRecruit(NucleosomeContact):
    source = "PMID 12679040. Borrow FLASH 1/(U T) capture and 2 T mean dwell."


class CtBPRetention(FlashConjugation):
    source = "PMID 12769861. Use the PC2 FLASH 1/(U T) transfer for one K428 site."


class CtBPExit(Component):
    source = "Assume 1 T residence of the unretained pulse. Transport machinery buffered."
    mobile: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    export_rate = parameter(1 / T, nonnegative=True)
    leave = flow(source=mobile, target=outside, rate=export_rate * mobile, publish_total=True)


mobile = cell.stock(nucleus, "newly_imported_ctbp1", U)
held = cell.stock(nucleus, "prc1_7546_ctbp1", U)
outside = cell.stock(cytosol, "unretained_ctbp1", U)
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, held, outside)}
parts: tuple[Component, ...] = (
    CtBPRecruit(reader=active, free=mobile, bound=held),
    CtBPRetention(bound=held, marked=ctbp1, ligase=active, loaded=charged, spent=free),
    CtBPExit(mobile=mobile, outside=outside),
    RemodelerAccess(pool=mobile).named("mobile_ctbp1_access"),
    RemodelerAccess(pool=held).named("prc7546_ctbp1_access"),
)

"""R-HSA-5696872. PMC7362391 reports ubiquitinated TOM20 in
human SH-SY5Y cells. Select unpaired membrane TOMM20 before pore
completion, distinct from anonymous l03_usp30 seed sites. Assume
one accessible mark delays incorporation until cleavage. Vary
USP30 and compare TOM core completion and RHOT1 editing. No
disassembly of mature import pores or transport failure assumed.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_rhot1 import parkin_p, charged, idle, editor, ubiquitin
from runs.contributions.l03_samm50 import tomm20
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_usp21 import Usp21Capture, Usp21Hydrolysis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import cycle, move, parameter, reads_amount


class ReceptorMark(Component):
    source = (
        "PMID 24896179. Borrow RHOT1 Parkin transfer 1/(U² T) "
        "per exposed outer-membrane receptor, one Ub from loaded E2."
    )
    ligase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    e2ub: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    tag = cycle(rate=transfer * ligase * receptor * e2ub,
                per_cycle=[move(1, receptor, modified), move(1, e2ub, free)], publish_extent=True)


tagged = cell.stock(cytosol, "unpaired_tomm20_ub", U)
held = cell.stock(cytosol, "usp30_tomm20_ub", U)
# Borrow USP21 unit encounter, 0.5/T escape and 1/T cleavage with
# buffered water. Hold one receptor, one Ub and one enzyme together.
parts: tuple[Component, ...] = (
    Access(pool=tomm20).named("tomm20_assembly_access"),
    Access(pool=editor).named("mitochondrial_usp30_access"),
    Access(pool=held).named("usp30_tomm20_access"),
    # Marked receptor is drawn by USP30 capture and by the proteasome
    # delivery of l03_tomm20_fate.
    Access(pool=tagged).named("unpaired_tomm20_ub_access"),
    ReceptorMark(ligase=parkin_p, receptor=tomm20, modified=tagged, e2ub=charged, free=idle),
    Usp21Capture(inhibitor=editor, partner=tagged, bound=held).named("usp30_bind_tomm20"),
    Usp21Hydrolysis(occupied=held, enzyme=editor, site=tomm20, returned=ubiquitin).named("usp30_edit_tomm20"),
)
start: dict[Stock, Quantity] = {held: 0 * U, tagged: 0 * U}

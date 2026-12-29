"""Transient SUMO1 occupancy of the RORA-positive ARNTL promoter.

Vary PIAS3 at fixed partner and CLOCK input. Follow shared p300 and
CLOCK-BMAL1 pairing. A marked site retains p300 and its RORA partner set
until editing. Count it in both promoter and coactivator balances.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, transcription as tx
from runs.contributions.l09_arf import charged, free, released
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nr5a1 import pias3
from runs.nuclear_inventory import cell, nucleus


class RoraResponse(Component):
    source = (
        "Reactome R-HSA-4719436. Select PIAS3. PMID 19041634 reports "
        "enhanced RORA reporter activity with SUMO modification. Assume "
        "this extends to ARNTL via prolonged coactivation. Hold one "
        "SUMO1 until buffered editing at 0.5/T like l09_arf. Borrow "
        "PIAS1 transfer rate and retain l07_arntl per-site transcription "
        "so full occupancy still contributes at most the site weight."
    )
    ligase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    sumo: Stock = reads_amount(U)
    productive: Stock = reads_amount(U)
    actb: Stock = reads_amount(U)
    aldh2: Stock = reads_amount(U)
    transcription: Flow = reads_flow(U / T)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    editing = parameter(0.5 / T, nonnegative=True)
    tag = cycle(rate=transfer * ligase * active * donor,
                per_cycle=[move(1, active, marked), move(1, donor, spent)],
                publish_extent=True)
    release = cycle(rate=editing * marked,
                    per_cycle=[move(1, marked, active), form(1, sumo)])
    include_marked = control(target=transcription,
                             replace=transcription.baseline + ac.elongation.turnover
                             * productive * marked / (actb + aldh2 + 1 * U))


marked = cell.stock(nucleus, "arntl_sumo1_rora_p300", U)
template = next(part for part in bm.parts if isinstance(part, bm.ArntlOutput))
response = RoraResponse(ligase=pias3, active=bm.active, marked=marked, donor=charged,
                        spent=free, sumo=released, productive=ac.productive,
                        actb=tx.actb_available, aldh2=tx.aldh2_available,
                        transcription=template.transcribe)
parts: tuple[Component, ...] = (response, Access(pool=bm.active).named("arntl_active_access"))
start: dict[Stock, Quantity] = {marked: 0 * U}

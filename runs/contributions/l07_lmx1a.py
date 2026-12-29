"""Q8TE12. LMX1A couples two inputs to the DAT promoter.

PMC2788512, mouse midbrain and differentiation studies, supports
LMX1A-dependent Nurr1 and Pitx3 expression. Transfer the responsive
component to a conditional human midbrain context. No assumption of
exclusivity over LMX1B. doi:10.1371/journal.pone.0030661 supports
an additional Nurr1 route into Pitx3. Model alternative productive
occupancy of one PITX3 promoter budget without additive counting.

Supply 0.001 U per locus and vary free LMX1A. Track NR4A2 available
for SUMO versus SLC6A3 and PITX3-mediated relief of SMRT. Each
site retains one transcription factor until release. Both PITX3
inputs feed one mRNA, and translation includes rapid nuclear import.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_nr4a2 import nr4a2
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_pitx3 import factor as pitx3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class MidbrainContact(PromoterBinding):
    source = "Assume NR4A2-like 1/(U T) accessible capture and 2 T residence for either factor."


lmx = cell.stock(nucleus, "available_lmx1a", U)
start: dict[Stock, Quantity] = {lmx: 0 * U}
parts: tuple[Component, ...] = (
    RemodelerAccess(pool=lmx).named("lmx1a_access"),
    RemodelerAccess(pool=pitx3).named("pitx3_free_access"),
)
for label, product, inputs in (("nr4a2", nr4a2, (lmx,)), ("pitx3", pitx3, (lmx, nr4a2))):
    site = cell.stock(nucleus, label + "_midbrain_promoter", U)
    message, busy, inactive = tuple(cell.stock(cytosol, label + "_" + key, U)
                                    for key in ("message", "ribosomes", "inactive"))
    start.update({s: 0 * U for s in (site, message, busy, inactive)})
    parts += (
        tr.MessageDecay(message=message, inactive=inactive).named(label + "_midbrain_decay"),
        tr.Translation(message=message, free=tr.free, engaged=busy,
                       product=product).named(label + "_midbrain_translation"),
        degradation(product, 0.1 / T, source="Assume a 10 T free lifetime, five promoter dwell times."),
    )
    if len(inputs) > 1:
        parts += (RemodelerAccess(pool=site).named(label + "_promoter_access"),)
    for i, factor in enumerate(inputs):
        name = f"{label}_midbrain_{i}"
        held = cell.stock(nucleus, name, U)
        start[held] = 0 * U
        parts += (
            MidbrainContact(free=factor, vacant=site, bound=held, opened=ac.opened,
                            closed=ac.closed).named(name + "_capture"),
            MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                        available=held, message=message).named(name + "_output"),
        )

"""New MTA1–HDAC2–RBBP4 cores feed the finite NuRD bridge pool.

R-HSA-9938418, PMID 27098840 and Low et al. Cell Reports
S221112472031439X support two RBBP contacts per MTA and a 2:2:4
core. Select MTA1 to retain compatibility with the HIC1 comparison.
Borrow the architecture for HDAC2. The 18100 copies/cell estimate
(PMID 35579278, primary hepatocyte total HDAC2) does not constrain
free nuclear HDAC2 here. MTA2 half-lives cannot calibrate MTA1.

Reassign 0.5 U preformed core into 1 U each MTA1 and HDAC2 and
2 U RBBP4. Compare equal amounts with and without DAXX occupancy.
Follow HDAC2 partitioning, new MBD bridges and PWWP2A recruitment.
Each arm holds one HDAC2 and one MTA1. The decorated arm additionally
holds two RBBP4. Count two arms per completed or recruited core.
Core turnover and independent optional supply remain with l07_nurd_bridge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_hdac2 import free as hdac2
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_nurd_bridge import core
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class MtaPair(NucleosomeContact):
    source = "R-HSA-9938418. Borrow DAXX 1/(U T) capture and 2 T reversible encounter."


class CoreCompletion(Component):
    source = (
        "PMID 27098840. Assume one RBBP4 encounter per vacant slot at "
        "1/(U T). Resolve two slots before pairing, without asserting "
        "physical assembly order. Use 0.5/(U T) identical-arm pairing. "
        "Keep assembled material together until existing core turnover."
    )
    bare: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    rbbp: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    contact = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(0.5 / (U * T), nonnegative=True)
    first = cycle(rate=2 * contact * bare * rbbp, per_cycle=[move(1, bare, single), spend(1, rbbp)])
    second = cycle(rate=contact * single * rbbp, per_cycle=[move(1, single, full), spend(1, rbbp)])
    finish = cycle(rate=pairing * full * full, per_cycle=[spend(2, full), form(1, product)],
                   publish_extent=True)


mta1 = cell.stock(nucleus, "available_mta1", U)
rbbp4 = cell.stock(nucleus, "available_rbbp4", U)
bare, single, full = (cell.stock(nucleus, f"mta1_hdac2_rbbp4_count_{i}", U) for i in range(3))
start: dict[Stock, Quantity] = {s: 0 * U for s in (mta1, rbbp4, bare, single, full)}
parts: tuple[Component, ...] = (
    MtaPair(reader=hdac2, free=mta1, bound=bare),
    CoreCompletion(bare=bare, single=single, full=full, rbbp=rbbp4, product=core),
    RemodelerAccess(pool=bare).named("mta1_hdac2_access"),
    RemodelerAccess(pool=rbbp4).named("rbbp4_core_access"),
)

"""MAR08246. At matched accessible lipid compare sphingomyelin
and sphingosylphosphocholine pulses. Both supply phosphocholine to
PCYT1A but only the latter supplies free sphingosine to SPHK1 directly.
Track the base and head separately. No acyl chain is released.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_chkb import phosphocholine
from runs.contributions.l09_sphingosine import lipid
from runs.contributions.l12_smpd3 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysoSphingomyelinCleavage(Component):
    source = (
        "PMID 14741383 supports SPC cleavage by human nSMase2. "
        "Use its cytosolic face (PMID 17349629) with pre-accessible "
        "SPC only. Borrow l12_smpd3 dilute unit activity 1/(U T), "
        "assuming low total occupancy. Water, H+ and Mg buffered."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    base: Stock = reads_amount(U)
    head: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * sites * substrate,
                      per_cycle=[move(1, substrate, base), form(1, head)], publish_extent=True)


spc = cell.stock(cytosol, "inner_sphingosylphosphocholine", U)
route = LysoSphingomyelinCleavage(sites=active, substrate=spc, base=lipid, head=phosphocholine)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {spc: 0 * U}

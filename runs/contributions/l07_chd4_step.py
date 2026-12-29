"""R-HSA-9944091. ATP-limited exit-side translocation by docked CHD4.

doi:10.1038/s41467-020-15183-2, single-nucleosome FRET pause
distributions support four or more ATP per 4–6 bp exit-side movement.
Use the lower estimate and lump the internal steps so a partially
translocated footprint never leaves the shared open/closed balance.
Assume one such movement occludes one sensitive site. Transfer this
mechanics estimate to both tagged and untagged CHD4 assemblies only.

Choose 1 U ATP midpoint from the initial cytosolic ATP scale with
rapid nuclear exchange. Preserve the MBD3 0.4/T request at 1 U each
site and ATP per unit motor before allocation. With scarce ATP expect
competition with other remodelers and reduced occlusion of loading
sites. Each completed move returns four ADP and Pi, retaining CHD4.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount


class Chd4Closure(Component):
    source = "Assumed 0.8/(U T) ATP-saturated site encounter and four coupled hydrolyses."
    enzyme: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    occluded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.8 / (U * T), nonnegative=True)
    midpoint = parameter(1 * U, within=(0.0001, 1000))
    remodel = cycle(
        rate=activity * enzyme * accessible * atp / (atp + midpoint),
        per_cycle=[move(1, accessible, occluded), move(4, atp, adp), form(4, pi)],
        publish_extent=True,
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}

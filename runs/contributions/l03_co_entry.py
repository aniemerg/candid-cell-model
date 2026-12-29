"""RE-9709366. Carbon monoxide reaches the inner membrane and slows complex IV.

Reactome R-HSA-9709366: CO translocates from the cytosol to the
mitochondrial inner membrane. l11_hmox2 makes cytosolic CO from heme
catabolism and nothing else read that pool, so the gas had no fate at
all. l10_complex_iv now reads an inner membrane CO pool as a
competitor of oxygen at the heme-copper site, on the evidence PMID
14556910 states: cytochrome oxidase is competitively and reversibly
inhibited by ligands that bind the ferrous heme, carbon monoxide among
them. This module carries the gas across.

Another component sees heme turnover reach respiration. CO from HMOX2
lowers cytochrome c oxidation, so the proton drive falls and with it
ATP synthesis, calcium, zinc, magnesium and potassium transport and
the reverse mode of l03_atp5if1, while reduced cytochrome c and
ubiquinol back up toward complex III. Matrix oxygen is unchanged by
the gas itself: it is read, not consumed, and competes only for the
site.

Limits. No carrier is named in the event and a small gas needs none,
so this is one effective permeation in both directions at an assumed
rate; nothing was read that measures it. The cytosolic pool starts
empty in l11_hmox2, so the default cell is unchanged until heme
catabolism runs. CO binding to other ferrous hemes in this cell, among
them the globins of l02_cygb and l03_ngb and the cytochromes of
complex III, is not modeled: unknown, not zero.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_complex_iv import monoxide as inside
from runs.contributions.l11_hmox2 import co as outside


class MonoxidePermeation(Component):
    source = (
        "R-HSA-9709366 for the direction and the destination. Assume a "
        "symmetric 1/T permeation, the scale l03_cpox uses for "
        "coproporphyrinogen entry and faster than the 0.1/T carriers of "
        "this cell, since a small neutral gas crosses membranes freely. "
        "Equal effective volumes on both sides. No measured rate."
    )
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    permeability = parameter(1 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=permeability * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * inside, publish_total=True)


parts: tuple[Component, ...] = (
    MonoxidePermeation(inside=inside, outside=outside).named("l03_carbon_monoxide_entry"),
)
# The inner membrane pool is read by complex IV in l10_complex_iv, which
# declares it, and the cytosolic pool keeps its owner in l11_hmox2.
# Illustrative: run heme catabolism and compare cytochrome c oxidation and
# the proton drive with and without this entry.
start: dict[Stock, Quantity] = {}

"""Q9Y3D8 RHEA:12973. Nuclear AK6 under rapid nucleotide exchange.

Human AK6 apparent Km 192 µM AMP (PMID 15630091) and 45 µM ATP
(PMID 22038794, adenylate kinase activity only). Combine provisionally
at the l12_ak8 1 mM/U scale. Exclude the separate ATPase activity
and pre-ribosome associated fraction. ATP export sees the net ADP
change while AMPK reads the redistributed AMP. Neither direction
changes total adenylates or 3 ATP + 2 ADP + AMP.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearAdenylateBuffer(Component):
    source = (
        "Borrow AK8 reversible saturation law, 0.3/T maximum and unit "
        "equilibrium ratio under buffered Mg. The two opposing rates "
        "share one enzyme capacity and converge at ADP² = ATP AMP."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    turnover = parameter(0.3 / T, nonnegative=True)
    _scale = turnover * enzyme / ((0.192 * U + mono) * (0.045 * U + tri) + di * di)
    forward = cycle(
        rate=_scale * mono * tri,
        per_cycle=[spend(1, mono), spend(1, tri), form(2, di)],
        publish_extent=True,
    )
    reverse = cycle(
        rate=_scale * di * di,
        per_cycle=[spend(2, di), form(1, mono), form(1, tri)],
        publish_extent=True,
    )


active = cell.stock(nucleus, "active_ak6", U)
reaction = NuclearAdenylateBuffer(enzyme=active, mono=amp, di=adp_c, tri=atp_c)
parts: tuple[Component, ...] = (
    reaction, Access(pool=amp).named("nucleocytosolic_amp_access"),
    synthesis(active, 0.05 * U / T, source="Assume balanced nuclear delivery at 1 U."),
    degradation(active, 0.05 / T, source="Borrow AK8 active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U}

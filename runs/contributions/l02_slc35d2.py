"""Saturable SLC35D2 delivery can feed POMGNT1 and MFNG.

Q76EJ3 RHEA:72695, PMID 15607426 Golgi localization. Select the
UDP-GlcNAc activity supported by both yeast expression studies.
Follow only a separately supplied carrier cohort beyond the unresolved
l11_slc35a5 capacity. Reuse SLC35D4 counterion allocation and ENTPD6
regeneration. No channeling to individual transferases.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_dolichol import ump
from runs.contributions.l02_glycan import donor
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l11_slc35a5 import counter, lumen
from runs.protein_turnover import degradation, synthesis


class GlcNAcExchange(Component):
    source = (
        "PMID 15082721 human HFRC1 in yeast. Apparent Km for UDP-GlcNAc "
        "8 micromolar, distinct from 2.1 micromolar UDP-glucose. Assume "
        "10 micromolar per U cytosolic UDP-GlcNAc, low luminal UMP, "
        "negligible reverse flux. Choose 1/T per carrier at saturating "
        "donor and unit UMP by analogy to SLC35D4. Ignore other solutes."
    )
    carrier: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    half = parameter(0.8 * U, within=(0.001, 1000))
    activity = parameter(1 / (U * T), nonnegative=True)
    exchange = cycle(rate=activity * carrier * counter * donor / (half + donor),
                     per_cycle=[move(1, donor, lumen), move(1, counter, returned)], publish_extent=True)


active = golgi_stock("active_slc35d2")
route = GlcNAcExchange(carrier=active, donor=donor, counter=counter, lumen=lumen, returned=ump)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional extra Golgi insertion beyond background."),
    degradation(active, 0.1 / T, source="Borrow SLC35A5 mean residence of 10 T."),
)
# Compare MFNG extent and ER donor consumption at equal Golgi UMP and
# EGF acceptor with 0 vs 1 U extra carrier. One uridyl group crosses
# each way per exchange. The UDP-GlcNAc transfer shifts one GlcNAc in.
start: dict[Stock, Quantity] = {active: 0 * U}

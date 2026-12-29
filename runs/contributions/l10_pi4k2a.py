"""Q9BTU6 RHEA:19877. PMID 12914695 supports Golgi PI4P supply
by resident PI4KIIalpha in mammalian cells. PMID 19211550 connects
palmitoylation with localization and activity. Count only the mature
Golgi-associated cohort. PI delivered by PITPNB or returned by SAC1
can feed this branch without ARF-dependent PI4KB recruitment. Count
the transferred phosphate in PI4P on either side of OSBP exchange
or in free phosphate after SAC1 hydrolysis.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend,
)
from cellmodel import move
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_osbp import pip
from runs.contributions.l11_sacm1l import product as golgi_pi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ResidentPiKinase(Component):
    source = (
        "Borrow fully recruited PI4KB dilute catalytic scale of 1/T "
        "at unit ATP and PI. Assume ATP half scale 1 U and accessible "
        "Golgi PI, with buffered Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(
        rate=activity * enzyme * lipid * atp / (1 * U + atp),
        per_cycle=[move(1, lipid, marked), move(1, atp, adp)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "golgi_palmitoylated_pi4k2a", U)
reaction = ResidentPiKinase(enzyme=active, lipid=golgi_pi, marked=pip, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    reaction,
    # The mature cohort is drawn by its loss and by l11_early_pi4k2a redistribution.
    Access(pool=active).named("golgi_pi4k2a_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced maturation at 1 U active enzyme."),
    degradation(active, 0.1 / T, source="Illustrative mean active lifetime 10 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, }

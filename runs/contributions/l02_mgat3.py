"""R-HSA-975926 Q09327. Select the biantennary G0 substrate.
Addition to core beta-Man gives one bisecting GlcNAc, leaving two
antennae rather than three. Approximate inhibition of later MGAT4,
MGAT5 and FUT8 as exclusion during this Golgi transit. Keep the
two terminal GlcNAc accessible to downstream galactosylation.

At fixed donor compare FUT8 and GnT-V use of G0. Each bisected
backbone costs one UDP-GlcNAc and releases one UDP. Presentation
credits two terminal sites but no additional backbone or hexose.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_fut8 import g0
from runs.contributions.l03_dystroglycan import golgi_stock, udp
from runs.contributions.l10_pomgnt2 import CoreM3Step
from runs.contributions.l11_slc35a5 import lumen
from runs.contributions.l12_lactose import site
from runs.protein_turnover import degradation, synthesis


class BisectG0(CoreM3Step):
    source = "R-HSA-975926. Assume dilute 1/(U² T) transfer as for FUT8 and buffered metals."


class BisectedTransit(Component):
    source = "Borrow l02_antennae 2 T transit with two accessible termini per bisected G0."
    cargo: Stock = reads_amount(U)
    backbone: Stock = reads_amount(U)
    termini: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    present = cycle(rate=transit * cargo,
                    per_cycle=[move(1, cargo, backbone), form(2, termini)], publish_extent=True)


active = golgi_stock("active_mgat3")
bisected = golgi_stock("g0_bisected")
presented = golgi_stock("g0_bisected_presented")
parts: tuple[Component, ...] = (
    BisectG0(active=active, site=g0, donor=lumen, product=bisected, released=udp),
    BisectedTransit(cargo=bisected, backbone=presented, termini=site),
    synthesis(active, 0 * U / T, source="Conditional Golgi GnT-III supply."),
    degradation(active, 0.05 / T, source="Borrow 20 T MGAT4B lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bisected: 0 * U, presented: 0 * U}

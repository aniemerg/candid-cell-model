"""O60296. PMID 16895905 reports higher Kir2.1 surface
abundance with GRIF-1 in HEK293 cells. Transfer the sign to
the optional sarcolemmal pool. doi:10.1038/s41467-021-24862-7
supports TRAK2-dependent kinesin activation in a different cargo
context. Motor-assisted outward delivery for this channel is a
hypothesis. Compare Kir2.1 potassium flux and SYNE4 occupancy
with equal total tetramers, retaining four subunits per tetramer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l08_kir21 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrakLoading(InhibitorBinding):
    source = (
        "One competent TRAK2 unit per channel-bearing carrier. "
        "Borrow SYNE4 1/(U T) capture and 2 T residence."
    )


class KirDelivery(Component):
    source = (
        "One active kinesin per carrier, assuming permissive tracks. "
        "Pool transit and insertion with one ATP equivalent as in "
        "the FHF motor pulse. Release motor and adaptor together. "
        "Surface retirement and ion exchange remain with Kir21."
    )
    loaded: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / (U * T), nonnegative=True)
    board = cycle(rate=association * loaded * motor,
                  per_cycle=[move(1, loaded, moving), spend(1, motor)])
    arrive = cycle(rate=transit * moving * atp,
                   per_cycle=[move(1, moving, surface), form(1, motor), form(1, adaptor),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


free, cargo, held, moving = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mobile_trak2", "outbound_kir21", "trak2_kir21", "kinesin1_trak2_kir21",
))
parts: tuple[Component, ...] = (
    TrakLoading(inhibitor=free, partner=cargo, bound=held),
    KirDelivery(loaded=held, motor=mobile, moving=moving, surface=active, adaptor=free,
                atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=held).named("trak2_kir21_access"),
    Access(pool=free).named("mobile_trak2_access"),
    synthesis(free, 0 * U / T, source="Optional TRAK2 pulse."),
    degradation(free, 0.05 / T, source="Borrow FHF free lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

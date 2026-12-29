"""Supply an additional PA2G4-bound pre-60S cohort instead of the
same amount of l08_lsg1.particle. Vary ZNF622 and follow auxilin access
and LSG1 recruitment. Each particle carries one NMD3 until LSG1 release.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l08_lsg1 import particle
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ExitTunnelRemodeling(Component):
    source = (
        "Q969S3, PMID 32669547 human NMD3-containing particles and "
        "PMID 27346687 DNAJC21 interactions with ZNF622, PA2G4 and "
        "HSPA8. Assume one ZNF622 and DNAJC21 recruited per early "
        "cytosolic particle, and one effective HSPA8 ATP cycle releasing "
        "PA2G4 before LSG1 completion. Pool factor departures and "
        "intermediate remodeling. Borrow auxilin ATP accounting and "
        "1 T unit-input transitions. Exact order and energy cost unknown."
    )
    precursor: Stock = reads_amount(U)
    zinc: Stock = reads_amount(U)
    cochaperone: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    engage = cycle(rate=recruitment * precursor * zinc * cochaperone,
                   per_cycle=[move(1, precursor, primed), spend(1, zinc), spend(1, cochaperone)])
    load = cycle(rate=capture * primed * hsc * atp,
                 per_cycle=[move(1, primed, held), spend(1, hsc), spend(1, atp)])
    remodel = cycle(rate=turnover * held,
                    per_cycle=[move(1, held, client), form(1, zinc), form(1, cochaperone),
                               form(1, hsc), form(1, adp), form(1, pi), form(1, released)],
                    publish_extent=True)


precursor, zinc, cochaperone, primed, held, released = (
    cell.stock(cytosol, name, U) for name in (
        "pa2g4_nmd3_pre60s", "free_znf622", "free_dnajc21", "znf622_dnajc21_pre60s",
        "znf622_dnajc21_pre60s_hspa8_atp", "released_pa2g4",
    )
)
route = ExitTunnelRemodeling(precursor=precursor, zinc=zinc, cochaperone=cochaperone, primed=primed,
                             hsc=hspa8, held=held, atp=atp_c, adp=adp_c, pi=phosphate_c,
                             released=released, client=particle)
parts: tuple[Component, ...] = (route, *(
    rule for stock, name in ((zinc, "znf622"), (cochaperone, "dnajc21")) for rule in (
        Access(pool=stock).named(name + "_access"),
        synthesis(stock, 0 * U / T, source="Optional free cytosolic supply."),
        degradation(stock, 0.1 / T, source="Borrow free LSG1 lifetime of 10 T."),
    )
))
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, zinc, cochaperone, primed, held, released)}

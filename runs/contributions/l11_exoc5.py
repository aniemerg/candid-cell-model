"""Compare Rab12 diversion and transferrin uptake with or without
ARF6-GTP at fixed exocyst. Both recruited and tethered retain one
active ARF6 and a complete exocyst. Tethered also holds one TFRC
and its apo-transferrin until exposure at the cell surface.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_rab15 import waiting, tfrc, apo
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arap2 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_exocyst import free, ready, cis
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SecTenRecruitment(SkaPairing):
    source = (
        "O00471 PMID 14662749 GTP-ARF6 interaction with Sec10 in "
        "post-endocytic recycling. Assume one accessible EXOC5 per "
        "assembled tether. Use 1/(U T) encounter and 0.5/T escape "
        "as for RalBP1. Assume engaged ARF6 protected from GAPs."
    )


class PeripheralReturn(Component):
    source = (
        "Select recycling TFRC as cargo at remodeling membranes. "
        "Assume one TFRC-apo unit per carrier, rapid ligand release "
        "at surface and intact switch release. Borrow exocyst capture "
        "and fusion at 1/T and 2/T with unit stocks. Use shared "
        "Rab12 endosomal allocation and NSF-dependent SNARE reset."
    )
    recruited: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    switch: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    cis: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    pairing = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * recruited * cargo,
                 per_cycle=[move(1, cargo, tethered), spend(1, recruited)])
    fuse = cycle(rate=pairing * tethered * ready,
                 per_cycle=[move(1, tethered, surface), form(1, ligand), form(1, switch),
                            form(1, tether), move(1, ready, cis)], publish_extent=True)


recruited = cell.stock(cytosol, "arf6_gtp_sec10_exocyst", U)
tethered = cell.stock(cytosol, "arf6_sec10_exocyst_tfrc_apo", U)
parts: tuple[Component, ...] = (
    Access(pool=recruited).named("arf6_sec10_access"),
    SecTenRecruitment(first=active, second=free, pair=recruited),
    PeripheralReturn(recruited=recruited, cargo=waiting, tethered=tethered, surface=tfrc,
                     ligand=apo, switch=active, tether=free, ready=ready, cis=cis),
)
start: dict[Stock, Quantity] = {recruited: 0 * U, tethered: 0 * U}

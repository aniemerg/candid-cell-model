"""An optional export-competent subset of CBC-bound Am messages.

Reactome R-HSA-159101. Human TREX contacts with ALY and THOC5 expose
the NXF1 RNA-binding domain (PMID 22893130). Assume one receptor pair
per cargo. The eligible cohort in l04_trex_loading represents EJC deposition and
TREX remodeling after DDX39B departure. Neither the cytosolic EJC
reader nor TREX-2 represents that nuclear assembly. DDX39B activation
is implicit. Return the TREX scaffold upon productive TAP loading. Keep the existing alternative bulk export route.

Compare 0.1 vs 1 U shared NXT1 with 1 U each NXF1, NXF5 and Am input.
Count one NXT1 per TAP pair, loaded and docked cargo alongside NXF5 states.
Occupied CBC is unavailable to SRRT. On pore handoff fold receptor and
CBC return into transit, neglecting their subsequent residence. RNA
still requires GLE1/DDX19B release before it is translation-accessible.
All factors are closed for this short pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_pcif1 as caps, l08_assembly as assembly, l09_srrt as cbc, l04_trex_loading as trex
from runs.contributions.l08_nup98 import resident, primed
from runs.nuclear_inventory import cell, nucleus


class TapLoading(Component):
    source = (
        "R-HSA-159101. Borrow NXF5 pairing and dissociation rates and "
        "2/T mobilization ceiling. Assume half of CBC cargo competent, "
        "1/T encounter at 1 U receptor and 1 T total docking and pore transit at reference NUP98."
    )
    tap: Stock = reads_amount(U)
    p15: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    cbc: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    # R-HSA-75096. Borrow l08_export resident plus primed NUP98 as
    # a pore availability signal. No change in NUP98 phosphorylation.
    # Assume buffered splice-factor release and equal 0.5 T delays at
    # 1 U accessible NUP98. Docked cargo can finish after pore loss.
    # At fixed loaded RNA compare 0.1 vs 1 U resident NUP98. Count
    # docked RNA in CBC and receptor totals until pore delivery.
    docking = parameter(2 / (U * T), nonnegative=True)
    transit = parameter(2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    competition = share(p15, capacity=ceiling * p15, grant=proportional)
    access = share(pair, capacity=ceiling * pair, grant=proportional)
    join = cycle(
        rate=pairing * tap * p15,
        per_cycle=[spend(1, tap), spend(1, p15), form(1, pair)],
    )
    split = cycle(
        rate=release * pair,
        per_cycle=[spend(1, pair), form(1, tap), form(1, p15)],
    )
    bind = cycle(
        rate=capture * cargo * pair,
        per_cycle=[spend(1, cargo), spend(1, pair), form(1, loaded), form(1, scaffold)],
        publish_extent=True,
    )
    dock = flow(source=loaded, target=docked, rate=docking * loaded * (resident + primed),
                publish_total=True)
    deliver = cycle(
        rate=transit * docked,
        per_cycle=[spend(1, docked), form(1, pair), form(1, cbc), form(1, pore)],
        publish_extent=True,
    )


tap = cell.stock(nucleus, "free_nxf1", U)
pair = cell.stock(nucleus, "nxf1_nxt1", U)
loaded = cell.stock(nucleus, "nxf1_nxt1_cbc_am", U)
docked = cell.stock(nucleus, "npc_nxf1_nxt1_cbc_am", U)
loading = TapLoading(tap=tap, p15=assembly.nxt1, pair=pair, cargo=trex.bound, scaffold=trex.free,
                     resident=resident, primed=primed, docked=docked,
                     loaded=loaded, cbc=cbc.free, pore=caps.plain_pore)
parts: tuple[Component, ...] = (loading,)
# NXT1 input remains optional under l08_assembly.
start: dict[Stock, Quantity] = {tap: 1 * U, pair: 0 * U, loaded: 0 * U, docked: 0 * U}

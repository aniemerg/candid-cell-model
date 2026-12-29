"""Q99567, PMC9727814 supports NUP88:NUP62:NUP214 heterotrimers.
Borrow l08_nup54 assembly order with NUP88 replacing NUP54 and
NUP214 replacing NUP58. Assume stable anchoring on permissive pores.
PMID 33589493 supports CRM1 engagement. Test a transient terminal
contact with NMD3 cargo as an assumption, without requiring the
contact for all exports.

At matched positive NUP62 and NMD3 export, vary NUP88 and compare
channel assembly and LSG1 delivery. Count one NUP62 in each pair,
trimer and docked state. Docked also retains one large subunit,
NMD3, XPO1 and Ran. Existing Ran machinery handles recovery.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_nup54 as channel, l05_nmd3 as export
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TerminalPoreBinding(Component):
    source = "Assume 1 T docking at 32 U free trimers, followed by ordinary RanBP2 stripping."
    trimer: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    ranbp2: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    capture = parameter(1 / (32 * U * T), nonnegative=True)
    bind = cycle(rate=capture * trimer * arrived, per_cycle=[move(1, arrived, docked), spend(1, trimer)])
    release = cycle(rate=export.pore.route.stripping * ranbp2 * docked,
                    per_cycle=[move(1, docked, delivered), form(1, stripped), form(1, trimer)],
                    publish_extent=True)


nup88, nup214, pair, trimer, docked = (cell.stock(cytosol, name, U) for name in (
    "free_nup88", "free_nup214", "nup88_nup62", "nup88_nup62_nup214", "nup214_xpo1_ran_nmd3_60s",
))
parts: tuple[Component, ...] = (
    channel.ChannelTrimer(central=nup88, first=channel.first, second=nup214,
                          pair=pair, trimer=trimer).named("nup88_assembly"),
    TerminalPoreBinding(trimer=trimer, arrived=export.arrived, docked=docked, ranbp2=export.pore.ranbp2,
                        stripped=export.pore.stripped, delivered=export.ddx.release.particle),
    Access(pool=channel.first).named("nup62_access"),
    Access(pool=export.arrived).named("nmd3_arrived_access"),
    *(rule for stock, label in ((nup88, "nup88"), (nup214, "nup214")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional cytoplasmic subunit input."),
        degradation(stock, 0.05 / T, source="Assume 20 T free lifetime, longer than assembly."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nup88, nup214, pair, trimer, docked)}

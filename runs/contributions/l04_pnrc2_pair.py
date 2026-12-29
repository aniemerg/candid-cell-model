"""PMID 23085078 resolves the human PNRC2:DCP1A interface. Assume
the pair can form before meeting marked UPF1 on a message. Compete
with the existing RNA-first order, returning both factors via the
same DCP2 hydrolysis. A single DCP1A cannot assist ALDH2 while paired.
Compare available DCP1A before and after an RNA pulse at matched PNRC2.
Include pair with each free, RNA-bound and bridged protein inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l04_pnrc2 as decay
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PreformedBridge(Component):
    source = "Assume reversible pairing as for cap partners and 1 T handoff at unit pair."
    marked: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * pair * marked,
                 per_cycle=[move(1, marked, assembled), spend(1, pair)], publish_extent=True)


pair = cell.stock(cytosol, "pnrc2_dcp1a", U)
parts: tuple[Component, ...] = (
    Access(pool=decay.pnrc2).named("free_pnrc2_access"),
    Access(pool=pair).named("pnrc2_dcp1a_access"),
    CapPartner(cap=decay.pnrc2, partner=decay.dcp1a, occupied=pair).named("pnrc2_preassembly"),
    PreformedBridge(marked=decay.nmd.marked, pair=pair, assembled=decay.bridged),
)
start: dict[Stock, Quantity] = {pair: 0 * U}

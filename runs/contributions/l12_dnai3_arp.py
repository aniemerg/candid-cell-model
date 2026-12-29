"""Q8IWG1. PMID 32128961 supports WDR63 binding and inhibition
of Arp2/3-dependent actin polymerization. Apply only to a free
cytosolic DNAI3 cohort. No binding assigned to chains incorporated
into dynein. The overlap of accessible assembly and actin-regulatory
pools is an assumption for a cell forming motile cilia.

At fixed DNAI3 and Arp2/3 vary available DNAI4 and DNAI7. Compare
DNAH2 recruitment with ACTB incorporation through branch growth.
Include inhibited once in both DNAI3 and intact Arp2/3 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_arp import free
from runs.contributions.l12_dnai3 import dnai3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChainPartition(Component):
    source = (
        "Assume one free chain per inhibited complex before branching. "
        "Borrow Arpin capture 0.7/(U T) and 0.3/T escape without "
        "assuming a shared epitope. Match intermediate-chain 2/T access."
    )
    chain: Stock = reads_amount(U)
    arp: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(chain, capacity=limit * chain, grant=proportional)
    bind = parameter(0.7 / (U * T), nonnegative=True)
    off = parameter(0.3 / T, nonnegative=True)
    inhibit = cycle(rate=bind * chain * arp,
                    per_cycle=[move(1, arp, held), spend(1, chain)], publish_extent=True)
    release = cycle(rate=off * held, per_cycle=[move(1, held, arp), form(1, chain)])


held = cell.stock(cytosol, "dnai3_arp2_3", U)
parts: tuple[Component, ...] = (ChainPartition(chain=dnai3, arp=free, held=held),)
start: dict[Stock, Quantity] = {held: 0 * U}

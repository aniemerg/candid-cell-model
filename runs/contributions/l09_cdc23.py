"""Q9UJX2. Human APC/C structure PMID 27120157 and eLife 100821
place coactivator contacts on APC8B/CDC23. PMID 19362536 supports
a role in activator dwell in yeast. Resolve the reverse of the
l09_cdc27 coactivator step only. CDC23 remains a scaffold within
the APC/C dimeric TPR architecture. No extra subunit synthesis or
ubiquitin transfer. Hepatocyte totals do not set mitotic occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, cycle, form, move, parameter, reads_amount, U
from runs.contributions.l09_cdc27 import active, ready, cdc20


class Cdc20Escape(Component):
    source = (
        "Assume rare coordinated release of the APC8 C-box and "
        "APC3 tail contacts. Use a 10 T residence like free APC/C "
        "retirement, conditional on a sustained exchange window. "
        "Set escape to 0.1/T versus zero to resolve the effect "
        "on MAD1 competition and securin commitment. No release "
        "from the MCC-protected or FZR1-associated states."
    )
    ligase: Stock = reads_amount(U)
    unoccupied: Stock = reads_amount(U)
    coactivator: Stock = reads_amount(U)
    escape = parameter(0 / T, nonnegative=True)
    detach = cycle(rate=escape * ligase,
                   per_cycle=[move(1, ligase, unoccupied), form(1, coactivator)],
                   publish_extent=True)


# One intact APC/C with two CDC23 chains survives every release.
# Return one competent CDC20 directly to its shared free pool.
route = Cdc20Escape(ligase=active, unoccupied=ready, coactivator=cdc20)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {}

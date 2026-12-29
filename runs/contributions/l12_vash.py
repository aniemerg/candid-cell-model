"""Reactome 99 R-HSA-8955712, PMID 29146869. Use active
SVBP:VASH1. Q7L8A9, PMID 31235910 reports alpha-tubulin C-terminal
tail Km 7.9 micromolar and kcat 44.5 per minute. These are tail assay
values. Neither intact dimer accessibility nor a U-to-concentration
conversion is known here. Borrow saturation only. Follow supplied soluble
alphaY-beta dimers before merging into the untyped IFT74 pool.
Never cleave that mixed pool again, since TTL escapees lack Tyr.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_dtd1 import l_tyr
from runs.contributions.l05_ttl import incoming
from runs.contributions.l06_ift74 import soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DimerCleavage(Component):
    source = (
        "Buffer water. Assume 1 U half-saturation and 0.2/T turnover, giving  "
        "0.1 U/T at unit complex and dimer, one fifth of TTL bypass to sample a minority soluble route. "
        "Use TTL bypass timing for direct entry to the assembly pool. "
        "Share at up to twice that bypass hazard. No polymer rate inferred."
    )
    enzyme: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    mixed: Stock = reads_amount(U)
    limit = parameter(1 / T, nonnegative=True)
    access = share(intact, capacity=limit * intact, grant=proportional)
    half = parameter(1 * U, within=(0.001, 1000))
    activity = parameter(0.2 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    cut = cycle(rate=activity * enzyme * intact / (half + intact),
                per_cycle=[move(1, intact, cleaved), form(1, tyr)], publish_extent=True)
    bypass = flow(source=intact, target=mixed, rate=release * intact, publish_total=True)


enzyme = cell.stock(cytosol, "active_svbp_vash1", U)
intact = cell.stock(cytosol, "incoming_tyrosinated_dimer", U)
reaction = DimerCleavage(enzyme=enzyme, intact=intact, cleaved=incoming, tyr=l_tyr, mixed=soluble)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(enzyme, 0.05 * U / T, source="Assume supply of assembled complexes balances 1 U."),
    degradation(enzyme, 0.05 / T, source="Borrow TTL lifetime of 20 T."),
)
# At fixed initial dimer total, substitute intact for soluble in the pulse.
# Net Tyr released by this route equals cleavage minus TTL ligation extent.
start: dict[Stock, Quantity] = {enzyme: 1 * U, intact: 0 * U}

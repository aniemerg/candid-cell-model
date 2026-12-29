"""CPX-8305 specifies two FMR1 proteins. PMC9712993 reports
post-initiation repression by human FMRP in vitro. MAP1B target
context from PMC10293283. Assume a homodimer can transiently pause
one committed MAP1B chain, independent of CYFIP1 cap inhibition.
Treat the site as the RNA in the 80S commitment, without an extra
template debit. Compare WAVE partner pulses at fixed MAP1B input
for completion and free ribosomes. Paused counts once in the 80S
total and twice in FMRP equivalents. No new FMRP supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_cap as cap, l06_cyfip1 as switch
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FmrpPair(Component):
    source = "Borrow cap association and release scales, correcting for unordered identical pairs."
    free: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    on_rate = parameter(2 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=on_rate * free * free / 2, per_cycle=[spend(2, free), form(1, pair)])
    split = cycle(rate=off_rate * pair, per_cycle=[spend(1, pair), form(2, free)])


pair = cell.stock(cytosol, "fmrp_homodimer", U)
paused = cell.stock(cytosol, "map1b_80s_fmrp_pair", U)
parts: tuple[Component, ...] = (
    FmrpPair(free=switch.released, pair=pair),
    # CPX-8322, PMID 26109663. l05_fxr2 owns cooperative DLG4
    # binding, one FMRP and one FXR2. Allocate the same released
    # monomers to it and homodimer assembly by stoichiometric demand.
    # Assume a 2/T mobilization ceiling matching the CYFIP1 switch.
    # Compare available FXR2 at fixed DLG4 and MAP1B for both outputs.
    Access(pool=switch.released).named("released_fmrp_access"),
    Access(pool=pair).named("fmrp_pair_access"),
    Access(pool=cap.engaged).named("map1b_chain_access"),
    cap.CapPartner(cap=cap.engaged, partner=pair, occupied=paused).named("fmrp_map1b_pause"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, paused: 0 * U}


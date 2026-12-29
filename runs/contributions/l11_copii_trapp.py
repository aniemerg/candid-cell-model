"""Compare proCTSC ERGIC arrival and GBF1 recruitment at fixed
LMAN1 with competing TRAPPC14 tethering. Each contact holds one
proCTSC-LMAN1, one coat slot, one TRAPPII and one Rab1B. Only
the first holds GDP. Released cargo retains LMAN1 until ERGIC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_lman_ctsc import loaded, outbound
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import free
from runs.contributions.l11_rab1b import gef, inactive, rab, gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CoatExchange(Component):
    source = (
        "R-HSA-5694439 SEC23-TRAPPC3 interaction PMID 17287728. "
        "Extrapolate yeast tethering to human TRAPPII per Reactome. "
        "Select LMAN1 proCTSC as a compatible loaded cohort. Allow "
        "basal uncoating before capture. Assume 1/(U² T) ternary "
        "encounter and 0.5/T escape. Borrow Rab1B unit exchange scales "
        "and lump uncoating with GTP capture, making active Rab1B "
        "available at the early Golgi. Existing transport owns transit."
    )
    coat: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    capacity: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    unload = parameter(1 / T, nonnegative=True)
    reload = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * coat * enzyme * resting,
                 per_cycle=[move(1, coat, bound), spend(1, enzyme), spend(1, resting)])
    abort = cycle(rate=escape * bound,
                  per_cycle=[move(1, bound, coat), form(1, enzyme), form(1, resting)])
    strip = cycle(rate=unload * bound, per_cycle=[move(1, bound, empty), form(1, displaced)])
    depart = cycle(rate=reload * empty * donor,
                   per_cycle=[move(1, empty, cargo), spend(1, donor), form(1, active),
                              form(1, enzyme), form(1, capacity)], publish_extent=True)


bound = cell.stock(cytosol, "copii_lman1_proctsc_trappii_rab1b_gdp", U)
empty = cell.stock(cytosol, "copii_lman1_proctsc_trappii_empty_rab1b", U)
parts: tuple[Component, ...] = (
    CoatExchange(coat=loaded, enzyme=gef, resting=inactive, bound=bound, empty=empty,
                 active=rab, capacity=free, cargo=outbound, donor=gtp, displaced=gdp),
    Access(pool=loaded).named("copii_proctsc_access"),
    Access(pool=bound).named("copii_trappii_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, empty: 0 * U}

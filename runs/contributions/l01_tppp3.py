"""Reversible p20 bundling protects a pair of polymer footprints.

Q9BW30, PMID 17105200. Human TPPP3/p20 bundled microtubules in vitro
and in cells. Model an optional accessible pair of adjacent tracks by
mass action. Geometry, oligomerization and exact footprint are unresolved.
Compare soluble return and IFT74 loading from equal polymer pulses with
or without p20. Count two polymerized dimers per bridge, no change of
nucleotide state, and one p20 equivalent per bridge.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PairCapture(Component):
    source = (
        "Assume effective pairing in 1 T at 1 U polymer, with proximity "
        "absorbed in the coefficient. Borrow l01_map4 protection until "
        "release and 2 T mean residence for lack of a p20 off rate."
    )
    binder: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bundle = cycle(rate=capture * binder * available * available,
                   per_cycle=[spend(1, binder), spend(2, available), form(1, paired)])
    open_pair = cycle(rate=release * paired,
                      per_cycle=[spend(1, paired), form(2, available), form(1, binder)])


free = cell.stock(cytosol, "available_tppp3", U)
bridge = cell.stock(cytosol, "tppp3_bridged_dimer_pair", U)
parts: tuple[Component, ...] = (
    PairCapture(binder=free, available=polymer, paired=bridge),
    Access(pool=free).named("tppp3_access"),
    synthesis(free, 0 * U / T, source="Conditional initial p20 pulse."),
    degradation(free, 0.05 / T, source="Assumed free lifetime 20 T as for p18."),
)
start: dict[Stock, Quantity] = {free: 0 * U, bridge: 0 * U}

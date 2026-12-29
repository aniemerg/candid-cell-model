"""P02538. PMID 20403371 supports K6A-K16 association in human
keratinocytes. PMID 9405470 reports weaker K16 heterotetramer
stability than K17 in vitro. Assume K6A can also pair with K17 in
coexpressing epithelium. Resolve dissociation before incorporation
only for K16. This is a stability comparison, not a fitted preference.

At fixed K6A and K17 vary K16. Compare K6B access to K17 and later
periplakin occupancy. Count each dimer once toward both chains,
each tetramer twice. Each contact added by either route retains two
K6A and two corresponding type I chains. Use extents after pooling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_krt75 import FollicularAssembly, k17
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class StablePair(FollicularAssembly):
    source = "Borrow K6B and K17 pairing, 1 T unit encounters and stable incorporation."


class ReversibleAssembly(Component):
    source = __doc__
    k6: Stock = reads_amount(U)
    k16: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    tetramer: Stock = reads_amount(U)
    contacts: Stock = reads_amount(U)
    # Match l01_krt75 dimer and tetramer encounters. Assume equal
    # 1/T hazards of tetramer breakup and filament incorporation.
    limit = parameter(2 / T, nonnegative=True)
    access = share(k6, capacity=limit * k6, grant=proportional)
    exits = share(tetramer, capacity=limit * tetramer, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    reverse = parameter(1 / T, nonnegative=True)
    commit = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=bind * k6 * k16, per_cycle=[move(1, k6, dimer), spend(1, k16)])
    join = cycle(rate=bind * dimer * dimer / 2, per_cycle=[spend(2, dimer), form(1, tetramer)])
    split = cycle(rate=reverse * tetramer, per_cycle=[spend(1, tetramer), form(2, dimer)])
    expose = flow(source=tetramer, target=contacts, rate=commit * tetramer, publish_total=True)


k6a, k16, stable, dimer, tetramer = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "soluble_krt6a", "soluble_krt16", "krt17_krt6a_dimer", "krt16_krt6a_dimer", "krt16_krt6a_tetramer",
    )
)
parts: tuple[Component, ...] = (
    StablePair(type_i=k17, type_ii=k6a, dimers=stable, contacts=accessible),
    ReversibleAssembly(k6=k6a, k16=k16, dimer=dimer, tetramer=tetramer, contacts=accessible),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

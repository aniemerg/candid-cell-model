"""Q8NFH4, PMID 22955883 (fission yeast Nup37:Nup120 structure)
and PMID 30883195 (metazoan NUP160 arm placement). Assume the human
arm is required for the fully assembled cohort tracked here. Do not
infer that incomplete human pores must be nonfunctional. Count ELYS
separately in l08_npc_seed, outside this arm.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l08_nup85 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class YSubassembly(Component):
    source = (
        "Assume stable one-to-one joining of supplied subassemblies "
        "on the same 1 T scale at unit input as the NUP85 arm."
    )
    left: Stock = reads_amount(U)
    right: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * left * right,
                 per_cycle=[move(1, left, product), spend(1, right)], publish_extent=True)


nup37, nup160, arm, stem = (
    cell.stock(cytosol, name, U) for name in
    ("free_nup37", "free_nup160", "nup37_nup160", "nup96_nup107_nup133")
)
parts: tuple[Component, ...] = (
    YSubassembly(left=nup160, right=nup37, product=arm).named("nup160_arm"),
    YSubassembly(left=arm, right=stem, product=rest).named("nup160_stem"),
)
# At equal stem and other-arm input vary NUP37 and follow SEC13 use.
# Free NUP37 + arm + cumulative stem joining accounts for this pulse.
start: dict[Stock, Quantity] = {s: 0 * U for s in (nup37, nup160, arm, stem)}

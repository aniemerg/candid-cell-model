"""O95219, PMC7375690. Human-cell data support heterodimeric
SNX4-SNX7 in ATG9A redistribution. Assume access to early endosomal
PI3P and one lipid equivalent per membrane complex. Resolve only a
supplemental pulse above l11_snx30 basal export. Free SNX4 can also
pair with available SNX30 and enter its existing endosomal cohort,
which already lumps membrane access and turnover.

Vary SNX7 at fixed free SNX4 and SNX30. Compare mobile ATG9A and
KIF16B-accessible PI3P. Count bound lipid once. Each heterodimer
retains one of each subunit. Include preassembled SNX30 supply and
retirement in SNX4 and SNX30 totals. Assume other forms stable on
a brief recruitment interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l11_inpp4a import product
from runs.contributions.l11_snx30 import sorter, resident, mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalSorting(Component):
    source = __doc__
    four: Stock = reads_amount(U)
    seven: Stock = reads_amount(U)
    thirty: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    pi3p: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    # Equal assumed unit pairing hazards. Borrow KIF16B capture and
    # escape times. Match basal export at 1 U membrane SNX4-SNX7.
    limit = parameter(2 / T, nonnegative=True)
    partners = share(four, capacity=limit * four, grant=proportional)
    access = share(resident, capacity=limit * resident, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    dock = parameter(1 / (U * T), nonnegative=True)
    leave = parameter(0.5 / T, nonnegative=True)
    assist = parameter(0.5 / (U * T), nonnegative=True)
    assemble = cycle(rate=bind * four * seven,
                     per_cycle=[move(1, four, pair), spend(1, seven)])
    alternate = cycle(rate=bind * four * thirty,
                      per_cycle=[move(1, four, other), spend(1, thirty)])
    recruit = cycle(rate=dock * pair * pi3p,
                    per_cycle=[move(1, pair, bound), spend(1, pi3p)])
    release = cycle(rate=leave * bound,
                    per_cycle=[move(1, bound, pair), form(1, pi3p)])
    export = flow(source=resident, target=mobile, rate=assist * bound * resident, publish_total=True)


four, seven, thirty, pair, bound = (
    cell.stock(cytosol, name, U) for name in (
        "free_snx4", "free_snx7", "free_snx30", "snx4_snx7", "snx4_snx7_pi3p",
    )
)
parts: tuple[Component, ...] = (
    EndosomalSorting(four=four, seven=seven, thirty=thirty, pair=pair, other=sorter,
                     pi3p=product, bound=bound, resident=resident, mobile=mobile),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (four, seven, thirty, pair, bound)}

"""PMID 21536646, mammalian cell assays support TMEM198-dependent
CK1 recruitment to LRP6. doi:10.1038/nature04185 supports sequential
phosphorylation. Use the existing membrane CK1 gamma representative,
not an isoform specificity claim. Resolve the second phosphorylation
after any existing priming input. At equal WNT input compare Axin
retention across a finite surface scaffold pulse. Count docked in
both CK1 and receptor totals. The scaffold exchanges rapidly and
is not retained through catalytic transfer.

Borrow 1/T transfer at unit ATP and 2/T access from LrpPriming.
Assume residual recruitment at a quarter of its unit association
rate and full recruitment at 1 U TMEM198, saturating at 1.75 times
that rate. Assume 2 T spontaneous residence without ATP."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move, share, proportional
from runs.contributions.l06_cdk14 import primed, ck1, docked, double
from runs.contributions.l10_exchange import atp_c, adp_c


class MembraneRecruitment(Component):
    source = __doc__
    scaffold: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ck1: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    limit = parameter(2 / T, nonnegative=True)
    access = share(ck1, capacity=limit * ck1, grant=proportional)
    binding = parameter(0.25 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(
        rate=binding * primed * ck1 * (1 + 6 * scaffold / (half + scaffold)),
        per_cycle=[move(1, primed, docked), spend(1, ck1)], publish_extent=True,
    )
    dissociate = cycle(rate=release * docked,
                       per_cycle=[move(1, docked, primed), form(1, ck1)])
    complete = cycle(rate=transfer * docked * atp,
                     per_cycle=[move(1, docked, double), move(1, atp, adp),
                                form(1, ck1)], publish_extent=True)
    options = share(docked, capacity=limit * docked, grant=proportional)


scaffold = cell.stock(cytosol, "surface_tmem198", U)
reaction = MembraneRecruitment(
    scaffold=scaffold,
    primed=primed,
    ck1=ck1,
    docked=docked,
    double=double,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    scaffold: 0 * U,
}

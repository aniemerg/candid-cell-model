"""R-HSA-2162188. COQ5 methylates MDMQ10H2 supplied by COQ6
on the matrix face. R-HSA-2162194 directs the resulting DMQ10H2
through NADH-dependent COQ7:COQ9 hydroxylation to 3-demethylubiquinol.
Use the shared reduced ring bound to the late unit in l03_rtn4ip1,
avoiding an artificial oxidation or extra RTN4IP1 reduction.
Existing late capacity includes COQ5 and its assembly and loss.

Compare resolved=1 with the original buffered approximation
(resolved=0) for SAM use and complex III input. Each explicit
completion uses two SAM, yielding two SAH, one oxygen and one
NADH yielding NAD+ and buffered water. Count a ring in DMQ10H2
and in the occupied late unit until release as ubiquinol. The
default leaves preexisting respiration assumptions unchanged.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, cycle, form, move, parameter, reads_amount, reads_flow, spend
from runs.contributions import l10_coq4 as upstream, l03_coq7 as late, l03_rtn4ip1 as finish
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class QuinolIntermediates(Component):
    source = (
        "Assume 1 T methylation at unit inputs as for terminal COQ3. "
        "Borrow COQ7 oxygenation scale from the oxidized substrate. "
        "Assume rapid release of DMQ10H2 before recapture."
    )
    buffered: Flow = reads_flow(U / T)
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    dmqh: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    resolved = parameter(0, within=(0, 1))
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * U * T), nonnegative=True)
    bypass = control(target=buffered, replace=buffered.baseline * (1 - resolved))
    methylate = cycle(
        rate=resolved * methylation * enzyme * precursor * donor,
        per_cycle=[move(1, precursor, dmqh), move(1, donor, spent)], publish_extent=True,
    )
    hydroxylate = cycle(
        rate=oxidation * enzyme * dmqh * reduced * oxygen,
        per_cycle=[spend(1, enzyme), spend(1, dmqh), move(1, reduced, oxidized),
                   spend(1, oxygen), form(1, held)], publish_extent=True,
    )


dmqh = cell.stock(matrix, "demethoxy_q10h2", U)
route = QuinolIntermediates(
    buffered=upstream.completion.finish, enzyme=upstream.late, precursor=upstream.dihydroxy,
    dmqh=dmqh, held=finish.reduced, donor=late.sam, spent=late.sah, reduced=late.nadh,
    oxidized=late.nad, oxygen=late.oxygen,
)
parts: tuple[Component, ...] = (route, Access(pool=upstream.dihydroxy).named("mdmq10h2_access"))
start: dict[Stock, Quantity] = {dmqh: 0 * U}

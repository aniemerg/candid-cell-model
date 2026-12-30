"""A low-affinity NADH comparison for reductive methionine synthase repair.

PMID 17892308 reports human reductase coenzyme Km values of
3540 micromolar NADH and 2.89 micromolar NADPH. The l06_mtrr scale
of 10 micromolar/U gives 354 U for NADH. The coenzyme observation
does not establish effective MTR reactivation by NADH. Treat this
arm as a conditional alternative to the NADPH route of RHEA:23908.
Both routes use the same MTRR population. NADH remains available
to LDH only when free.

Borrow the 0.5/T paired turnover reference and 1 U aggregate client
and SAM midpoints. Release one NAD+ after two single-electron
recoveries and two methyl transfers. Each recovered MTR uses one SAM
and returns one SAH. Grouping preserves electron and methyl accounting
without asserting a physical pair of clients. Retain both cobalamins
on the synthases. Use rapid exchange of the shared methyl donor pool.

Each occupied complex carries one enzyme and one substrate. Only the
free enzyme follows any existing loss process. Assume 0.1 of
the reference turnover, giving 0.05/T, and escape at 1
times turnover. Use the assay midpoint (354 U).
Capture uses (off + turnover) / midpoint in 1/(U T), preserving the
chosen half-response for an isolated branch with saturating partners.
Shared access limits and competing substrates can shift this response.
The apparent midpoint does not fix microscopic binding or tissue flux. Buffer water and any untracked ions.
New substrate pools start empty pending supply. No measured absence
is implied by a zero start.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_ldh4 import nadh
from runs.contributions.l06_mtrr import active as enzyme
from runs.contributions.l06_mtrr import inactive
from runs.contributions.l07_kmt2a import sah
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l10_mtr import active as holo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Conversion17892308(Component):
    source = (
        "PMID:17892308. Q9UBK8, illustrative reductant substitution. "
        "Assume capture in 1/(U T) followed by dissociation or turnover "
        "in 1/T. Borrow ion and cargo scales from the paired routes. Kinetic scales are illustrative."
    )
    enzyme: Stock = reads_amount(U)
    nadh: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    sam: Stock = reads_amount(U)
    nad: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    sah: Stock = reads_amount(U)
    bound_17892308: Stock = reads_amount(U)
    midpoint = parameter(354 * U, within=(0.000001, 1000))
    off = parameter(0.05 / T, nonnegative=True)
    turnover = parameter(0.05 / T, nonnegative=True)
    half_inactive = parameter(1 * U, within=(0.001, 1000))
    half_sam = parameter(1 * U, within=(0.001, 1000))
    bind = cycle(
        rate=(off + turnover) / midpoint * enzyme * nadh,
        per_cycle=[move(1, enzyme, bound_17892308), spend(1, nadh)],
    )
    release = cycle(
        rate=off * bound_17892308,
        per_cycle=[move(1, bound_17892308, enzyme), form(1, nadh)],
    )
    convert = cycle(
        rate=turnover * bound_17892308 * inactive / (half_inactive + inactive) * sam / (half_sam + sam),
        per_cycle=[
            move(1, bound_17892308, enzyme),
            spend(2, inactive),
            spend(2, sam),
            form(1, nad),
            form(2, holo),
            form(2, sah),
        ],
        publish_extent=True,
    )


bound_17892308 = cell.stock(cytosol, "mtrr_nadh_bound_nadh_17892308", U)
parts: tuple[Component, ...] = (
    Conversion17892308(
        enzyme=enzyme, nadh=nadh, inactive=inactive,
        sam=sam, nad=nad, holo=holo, sah=sah, bound_17892308=bound_17892308,
    ).named("met_mtrr_nadh_17892308"),
    Access(pool=bound_17892308, ceiling=4 / T).named("met_mtrr_nadh_17892308_bound_access"),
)
start: dict[Stock, Quantity] = {
    bound_17892308: 0 * U,
}

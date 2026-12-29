"""R-HSA-156826 and human cell work PMID 14567916. In the induced
myeloid state supply a distinct pulse of 60S bearing phosphorylated
L13a instead of the corresponding unpaired subunits. Treat residual
60S as joining competent and unable to donate L13a a second time.
PMC5815886 motivates assembly with GAPDH and pre-GAIT (phosphorylated
EPRS1 and NSAP1). Supply pre-GAIT separately from active synthetase.
Assume one available GAPDH unit per assembly and stable GAIT on this
interval. Use 1 T release and assembly at unit inputs after the
unmodeled induction delay. The measured induction time is not used."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l05_processome import spare
from runs.contributions.l05_gait import gait
from runs.contributions.l10_gapdh import gapdh


class L13aRelease(Component):
    source = __doc__
    primed: Stock = reads_amount(U)
    freed: Stock = reads_amount(U)
    pre: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    gait: Stock = reads_amount(U)
    gapdh: Stock = reads_amount(U)
    release = parameter(1 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    dissociate = cycle(rate=release * primed,
                       per_cycle=[spend(1, primed), form(1, spare), form(1, freed)],
                       publish_extent=True)
    assemble = cycle(rate=assembly * freed * pre * gapdh,
                     per_cycle=[spend(1, freed), spend(1, pre), spend(1, gapdh), form(1, gait)],
                     publish_extent=True)


primed = cell.stock(cytosol, "unpaired_60s_phospho_l13a", U)
freed = cell.stock(cytosol, "released_phospho_l13a", U)
pre = cell.stock(cytosol, "pre_gait_eprs_nsap1", U)
reaction = L13aRelease(
    primed=primed,
    freed=freed,
    pre=pre,
    spare=spare,
    gait=gait,
    gapdh=gapdh,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    primed: 0 * U,
    freed: 0 * U,
    pre: 0 * U,
}

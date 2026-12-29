"""P46060, PMID 14585972. In vitro hydrolysis is possible without
RanBP1. Restrict this arm to exposed cytosolic Ran-GTP. The binary
complex diverts soluble GAP from the RanBP1 route and Ran from TNPO1.
One Ran-GDP returns for exchange with one inorganic phosphate released.
Buffer water. Assume half the assisted encounter coefficient and the
same 1/T effective hydrolysis plus release as l08_ranbp1. No conversion
from assay seconds to T. Do not recruit the envelope SUMO cohort."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l08_ranbp1 import gap, gtp, ran, phosphate_c


class BinaryRanReset(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    encounter = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=encounter * gap * loaded,
                    per_cycle=[spend(1, gap), spend(1, loaded), form(1, held)], publish_extent=True)
    hydrolyze = cycle(rate=turnover * held,
                      per_cycle=[spend(1, held), form(1, gap), form(1, gdp), form(1, pi)],
                      publish_extent=True)


held = cell.stock(cytosol, "ran_gtp_soluble_rangap1", U)
reaction = BinaryRanReset(
    held=held,
    gap=gap,
    loaded=gtp,
    gdp=ran,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    held: 0 * U,
}

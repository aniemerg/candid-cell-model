"""UPF-Q9P0N9-Q9UBS0. TBC1D7 keeps TSC1 and TSC2 together.

PMID 22795129 (Dibble et al. 2012, human cell lines, read at
PMC3693578): TBC1D7 knockdown partly separates TSC1 from TSC2,
lowers Rheb GAP activity and raises S6K phosphorylation. About 40 to
50 percent of TBC1D7 sits in the complex, and its free pool is lost
over a 3 h chase while the bound pool stays.

In l02_tsc1 a tetramer without TBC1D7 waited forever for its last
subunit. Here it falls back into a TSC1 dimer and two TSC2 clients,
which must pass HSP90 again, and free TBC1D7 is short-lived. At equal
TSC1 and TSC2 vary TBC1D7 and follow active_tsc1_tsc2_tbc1d7, then
RHEB-GTP in l09_rheb, S6K2 activation in l09_rheb_s6k2 and marked 40S.
TBC1D7 has no direct contact with S6K2. Count TSC2 as client, in one
of the HSP90 passes, tetramer or complete. All inputs start at zero.
Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_tsc1 import client, final, pair, tetramer
from runs.protein_turnover import degradation, synthesis


class UncappedTetramerSplit(Component):
    source = (
        "PMID 22795129 is qualitative. Assume 0.25/T separation of "
        "the uncapped tetramer against 1/(U T) TBC1D7 capture in "
        "l02_tsc1, so half of it splits at 0.25 U free TBC1D7. "
        "Assume the complete complex does not split and both TSC2 "
        "leave in one step."
    )
    tetramer: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    separation = parameter(0.25 / T, nonnegative=True)
    split = cycle(rate=separation * tetramer,
                  per_cycle=[move(1, tetramer, scaffold), form(2, client)], publish_extent=True)


parts: tuple[Component, ...] = (
    UncappedTetramerSplit(tetramer=tetramer, scaffold=pair,
                          client=client).named("l09_tbc1d7_uncapped_split"),
    synthesis(final, 0 * U / T, source="Optional TBC1D7 supply. No Translation makes it."),
    degradation(final, 0.5 / T, source=(
        "PMID 22795129 loss of free TBC1D7 within a 3 h chase, without a fitted "
        "half-life. Assume 2 T, faster than the 20 T of the complete complex.")),
)
start: dict[Stock, Quantity] = {}

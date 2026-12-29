"""R-HSA-2990840. Count SUMO1 precursor and released tetrapeptide.

Human SENP profiling (PMID 17591783) motivates SENP1 > SENP2 > SENP5
activity for this substrate. Model the nucleoplasmic accessible fraction
of each enzyme, separate from the pooled pore editing capacity. Water
is buffered. A new precursor contributes one SUMO1 to the l09_arf balance
only after cleavage. The tail count records cumulative maturation even
as l10_uba2 consumes the common mature SUMO1 pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_arf import released
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class SumoOneProcessing(Component):
    source = (
        "Use the synthetic E1 transfer scale 1/(U T) for SENP1 and "
        "successive twofold reductions to represent rank only. "
        "Add independent low-load contributions to a common cut."
    )
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    fifth: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    peptide: Stock = reads_amount(U)
    k1 = parameter(1 / (U * T), nonnegative=True)
    k2 = parameter(0.5 / (U * T), nonnegative=True)
    k5 = parameter(0.25 / (U * T), nonnegative=True)
    cleave = cycle(
        rate=(k1 * first + k2 * second + k5 * fifth) * precursor,
        per_cycle=[move(1, precursor, mature), form(1, peptide)],
        publish_extent=True,
    )


senp1 = cell.stock(nucleus, "active_senp1", U)
senp2 = cell.stock(nucleus, "active_senp2", U)
senp5 = cell.stock(nucleus, "active_senp5", U)
enzymes = (senp1, senp2, senp5)
precursor = cell.stock(nucleus, "sumo1_precursor", U)
tail = cell.stock(nucleus, "sumo1_tetrapeptide", U)
processing = SumoOneProcessing(
    first=senp1, second=senp2, fifth=senp5, precursor=precursor, mature=released, peptide=tail,
)
parts: tuple[Component, ...] = (
    processing,
    *(synthesis(e, 0.05 * U / T, source="Assume delivery balances loss at 0.5 U like E1.")
      for e in enzymes),
    *(degradation(e, 0.1 / T, source="Borrow E1 mean active lifetime of 10 T.") for e in enzymes),
)
start: dict[Stock, Quantity] = {
    **{e: 0.5 * U for e in enzymes}, precursor: 0 * U, tail: 0 * U,
}

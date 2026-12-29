"""Optional assembly pulse beginning with already processed PMEL.

P40967 GO:0032438 and rows 261170-71 (IPI self-association). PMID
21962903 implicates CD63 in intraluminal sorting of the PMEL luminal
domain. Represent the fraction already sorted and cleaved at the time
of the pulse, without inferring the upstream protease or cleavage yield.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l08_bloc3 import cargo, melanosome
from runs.nuclear_inventory import cell


class PigmentScaffold(Component):
    source = (
        "PMC3174228, mouse Pmel loss changes melanosome shape with residual "
        "pigmentation. Allow substantial baseline cargo acceptance. Hypothesize "
        "that organized matrix increases the rate of productive VAMP7 delivery. "
        "No direct PMEL-SNARE interaction or obligatory gate is implied."
    )
    processed: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    awaiting: Stock = reads_amount(U)
    # Effective pair encounter with two PMEL equivalents retained in matrix.
    # At 1 U the initial depletion hazard is 1/T. No fibril number inferred.
    association = parameter(0.5 / (U * T), nonnegative=True)
    build = cycle(rate=association * processed * processed,
                  per_cycle=[move(2, processed, scaffold)], publish_extent=True)
    # At 0.25 U ready VAMP7, the initial demand in the BLOC-3 pulse is
    # 0.25/T per cargo U. Assume capacity rises from 80% to 120% of this.
    basal = parameter(0.2 / T, nonnegative=True)
    gain = parameter(0.1 / (U * T), nonnegative=True)
    acceptance = share(awaiting, capacity=(basal + gain * scaffold) * awaiting, grant=proportional)


processed = cell.stock(melanosome, "processed_pmel", U)
scaffold = cell.stock(melanosome, "matrix_pmel", U)
assembly = PigmentScaffold(processed=processed, scaffold=scaffold, awaiting=cargo)
parts: tuple[Component, ...] = (assembly,)
# Add 1 U processed material alongside the optional BLOC-3 pulse. Its
# sum with scaffold is conserved independently of cargo and VAMP7.
start: dict[Stock, Quantity] = {processed: 0 * U, scaffold: 0 * U}

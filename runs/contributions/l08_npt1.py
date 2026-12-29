"""Q14916 RHEA:71255. Human NPT1 in oocytes, PMID 7826357,
apparent phosphate Km 0.29 mM gives 0.29 U under the NaPi-IIa bath
mapping of 1 mM/U. This is a conditional assay mode. PMC2924012
also demonstrates organic anion export, omitted here. No assumption
about how much proximal tubule phosphate normally enters via NPT1.

Compare NaPi-IIc recovery and sodium pump demand with or without a
unit NPT1 pulse at low bath phosphate. Allocation in l08_napi2c can
limit total recovery. One successful NPT1 event relocates three Na
and one phosphate from finite bath stocks to their cytosolic pools.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_plpp3 import phosphate
from runs.contributions.l10_nak import sodium_in, sodium_out, phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Npt1(Component):
    source = (
        "Match NaPi-IIa 0.4/T maximum and 3 U Na midpoint to isolate "
        "phosphate affinity. Lump sodium occupancy, fixed voltage and "
        "permissive pH, short inward gradient only."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    maximum = parameter(0.4 / T, nonnegative=True)
    km = parameter(0.29 * U, within=(0.001, 1000))
    uptake = cycle(rate=maximum * carrier * bath / (bath + km) * no / (no + 3 * U),
                   per_cycle=[move(1, bath, inside), move(3, no, ni)], publish_extent=True)


carrier = cell.stock(cytosol, "apical_slc17a1", U)
route = Npt1(carrier=carrier, bath=phosphate, inside=phosphate_c, no=sodium_out, ni=sodium_in)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional surface pulse."),
    degradation(carrier, 0.1 / T, source="Borrow free NaPi-IIa 10 T residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}

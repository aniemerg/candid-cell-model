"""Track Golgi access to the same donor consumed by ER glycan assembly.

Supply a lumenal UMP pulse (1 U) to compare with and without active
SLC35A5. Initially empty by design to isolate the existing ER cohort.
Measure exchange.extent and l02_glycan.transfer usage. Every exchange
moves one uridyl group each way. No luminal donor recycling is implied.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_glycan import donor
from runs.contributions.l02_dolichol import ump
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolgiDonorExchange(Component):
    source = (
        "R03 Q9BS91 rows 649890 (IMP), 649894 (IDA). "
        "doi:10.3390/ijms20020276 Fig 5: HepG2 Golgi vesicles retain some "
        "UDP-GlcNAc uptake without SLC35A5. Model a facilitation term, "
        "leaving direct transport unresolved. The 50% loss was for UDP-GlcA. "
        "Borrow UMP exchange from Waldman & Rudnick, Biochemistry 29:44-52 "
        "(1990). Assume net import with one UMP displaced. Choose unit-input "
        "total 1 U/T as in ER transfer, assigning an illustrative minority "
        "of 0.25 U/T to SLC35A5-dependent activity."
    )
    facilitator: Stock = reads_amount(U)
    background: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    basal = parameter(0.75 / (U * U * T), nonnegative=True)
    enhancement = parameter(0.25 / (U * U * U * T), nonnegative=True)
    exchange = cycle(
        rate=(basal + enhancement * facilitator) * background * donor * counter,
        per_cycle=[move(1, donor, lumen), move(1, counter, released)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "golgi_slc35a5", U)
carriers = cell.stock(cytosol, "golgi_udp_glcnac_transport_capacity", U)
lumen = cell.stock(cytosol, "golgi_udp_glcnac", U)
counter = cell.stock(cytosol, "golgi_ump", U)
transport = GolgiDonorExchange(
    facilitator=active, background=carriers, donor=donor, lumen=lumen, counter=counter, released=ump,
)
parts: tuple[Component, ...] = (
    transport,
    *(part for protein in (active, carriers) for part in (
        synthesis(protein, 0.1 * U / T, source="Synthetic delivery balances loss at 1 U."),
        degradation(protein, 0.1 / T, source="Assume slow replacement over ten donor times."),
    )),
)
start: dict[Stock, Quantity] = {active: 1 * U, carriers: 1 * U, lumen: 0 * U, counter: 0 * U}

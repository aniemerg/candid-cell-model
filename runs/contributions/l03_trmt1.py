"""Q9NXH9 isoform 1, RHEA:43140, PMID 28784718. PMC11831618 Fig 5F
shows human mt-Ile G26 dimethylation depends on mitochondrial targeting.
Follow a separate G9-marked pulse through both transfers before mixing
with the IARS2 substrate pool (which leaves G26 unspecified). Ordering
is conditional. No intrinsic G26 requirement for charging is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_m1g9 import marked
from runs.contributions.l03_mettl8 import sam, sah
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IleG26(Component):
    source = "Borrow METTL8 coefficient per transfer. Buffer protons, use equal sequential rates."
    enzyme: Stock = reads_amount(U)
    initial: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(rate=k * enzyme * donor * initial,
                  per_cycle=[spend(1, initial), spend(1, donor), form(1, mono), form(1, released)],
                  publish_extent=True)
    second = cycle(rate=k * enzyme * donor * mono,
                   per_cycle=[spend(1, mono), spend(1, donor), form(1, ready), form(1, released)],
                   publish_extent=True)


active = cell.stock(matrix, "active_trmt1_isoform1", U)
bare = cell.stock(matrix, "mt_ile_m1g9_g26_pulse", U)
mono = cell.stock(matrix, "mt_ile_m1g9_m2g26_pulse", U)
parts: tuple[Component, ...] = (
    IleG26(enzyme=active, initial=bare, mono=mono, ready=marked, donor=sam, released=sah),
    synthesis(active, 0.05 * U / T, source="Balance assumed unit matrix cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative IARS2 mean lifetime of 20 T."),
)
# Vary TRMT1 at fixed pulse and Ile. SAH extent equals mono remaining
# plus twice the contribution to free or charged IARS2 substrate.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, mono: 0 * U}

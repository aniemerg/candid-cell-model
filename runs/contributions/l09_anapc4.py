"""Q9UJX5. doi:10.1038/s41467-018-03486-4 supports mitotic
APC4 SUMO2 at Lys772 and Lys798. Select the Lys772-only cohort
with permissive phosphorylation. Cell Reports S2211124721002436
reports reduced MCC affinity. Extrapolate to this single mark.
Compare securin commitment at matched checkpoint and SUMO supply.
Use nuclear UBC9 only in a post-envelope-breakdown window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mad2l1 import checkpoint
from runs.contributions.l09_securin import MitoticTagging, active, paired, donor, free, associated, tagged
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_sumo2 import charged, free as ubc9
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Apc4Mark(Component):
    source = (
        "Borrow unit transfer from RXRA. Assume half the basal "
        "MCC association rate and 2 T residence instead of stable "
        "retention. Limit to a short securin pulse before coactivator "
        "exchange, deSUMOylation and marked ligase retirement. Set "
        "access to one only for this mitotic compartment."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    mcc: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    access = parameter(0, within=(0, 1))
    transfer = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    conjugate = cycle(rate=access * transfer * ligase * donor,
                      per_cycle=[move(1, ligase, marked), move(1, donor, idle)])
    inhibit = cycle(rate=binding * marked * mcc,
                    per_cycle=[move(1, marked, held), spend(1, mcc)])
    detach = cycle(rate=escape * held,
                   per_cycle=[move(1, held, marked), form(1, mcc)])


marked = cell.stock(cytosol, "apc4_k772_sumo2_cdc20", U)
held = cell.stock(cytosol, "apc4_k772_sumo2_cdc20_mcc", U)
# Each marked complex retains one SUMO2 and one APC-bound CDC20.
# Held adds the second CDC20 inside MCC. Match basal securin rates.
route = Apc4Mark(ligase=active, donor=charged, idle=ubc9, marked=marked, mcc=checkpoint, held=held)
parts: tuple[Component, ...] = (
    route,
    Access(pool=checkpoint).named("mcc_apc4_access"),
    Access(pool=free).named("free_securin_access"),
    Access(pool=associated).named("associated_securin_access"),
    MitoticTagging(ligase=marked, opposed=paired, donor=donor, free=free,
                   associated=associated, tagged=tagged).named("sumo_apc4_securin"),
)
start: dict[Stock, Quantity] = {marked: 0 * U, held: 0 * U}

"""R-HSA-9838627, PMIDs 31327635 and 30544562. Choose two
alternative orphan inner membrane clients, MT-CO1 and MT-ATP6.
Count one chain per occupied AFG3L2 homohexamer. Exclude assembled
complexes and the distinct SPG7 heteromer. Assume a window of
exposure between insertion and assembly, without selecting a lesion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_afg3l2 import active
from runs.contributions.l03_mtatp6 import six
from runs.contributions.l03_trmt61b import protein
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class OrphanCapture(Component):
    source = (
        "Assume dilute reversible capture at half the unit assembly "
        "coefficient and 1 T release. Borrow the AFG3L2 minimum one "
        "ATP budget and unit ATP midpoint for committed degradation. "
        "Bound protease is protected from retirement."
    )
    protease: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    retired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * protease * chain,
                 per_cycle=[spend(1, protease), move(1, chain, bound)])
    leave = cycle(rate=release * bound, per_cycle=[form(1, protease), move(1, bound, chain)])
    remove = cycle(
        rate=turnover * bound * atp / (1 * U + atp),
        per_cycle=[move(1, bound, retired), form(1, protease), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


def client(name, chain):
    held = cell.stock(matrix, f"afg3l2_bound_{name}", U)
    retired = cell.stock(matrix, f"afg3l2_retired_{name}", U)
    route = OrphanCapture(protease=active, chain=chain, bound=held, retired=retired,
                          atp=atp_m, adp=adp_m, pi=phosphate)
    return (route.named(f"afg3l2_capture_{name}"),
            Access(pool=chain).named(f"free_{name}_access"),
            Access(pool=held).named(f"afg3l2_bound_{name}_access")), {held: 0 * U, retired: 0 * U}


co1, first = client("mt_co1", protein)
atp6, second = client("mt_atp6", six)
# At equal CO1 supply delay ATP synthase docking. Include both held
# pools in AFG3L2 totals and compare MRPL32 maturation and CO1 joining.
parts: tuple[Component, ...] = (*co1, *atp6, Access(pool=active).named("afg3l2_free_access"))
start: dict[Stock, Quantity] = {**first, **second}

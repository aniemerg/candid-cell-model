"""CORUM 6510, PMID 25208486. Human heart association and
cardiomyocyte signaling support ILK upstream of CaMKII and PLN
Thr17. Approximate the local gain by improved kinase access in
the occupied complex. No direct ILK phosphate transfer.

In the cardiac pulse vary LIMS2 at fixed ILK and free CaMKII.
Follow shared Thr17 product and Ca recovery across both pump states.
Each ternary retains one ILK, one SERCA2a and one unmarked PLN.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_sptbn4 import free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_serca import serca, monomer, stored
from runs.contributions.l11_pln_t17 import marked
from runs.contributions.l12_rsu1 import ilk
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CostamereRecovery(Component):
    source = (
        "Assume concerted 1:1:1 assembly at unit inputs in 1 T and "
        "2 T residence before dissociation. Borrow l10_serca turnover "
        "and use its 1 U inhibitory shift for occupied pumps (half "
        "activation at 1 U calcium). Assume twofold local increase "
        "over l11_pln_t17 at matched kinase and ATP. Release all "
        "partners on modification. Ignore turnover during occupancy."
    )
    scaffold: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    pln: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ca: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    turnover = parameter(0.4 / (U * T), nonnegative=True)
    half = parameter(1 * U, nonnegative=True)
    assemble = cycle(rate=on * scaffold * pump * pln,
                     per_cycle=[move(1, pump, bound), spend(1, scaffold), spend(1, pln)])
    release = cycle(rate=off * bound,
                    per_cycle=[move(1, bound, pump), form(1, scaffold), form(1, pln)])
    mark = cycle(rate=transfer * kinase * bound * atp,
                 per_cycle=[move(1, bound, pump), form(1, scaffold), form(1, product),
                            move(1, atp, adp)], publish_extent=True)
    uptake = cycle(rate=turnover * bound * atp * ca * ca / (ca * ca + half * half),
                   per_cycle=[move(2, ca, lumen), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)


bound = cell.stock(cytosol, "cardiac_ilk_serca2a_pln", U)
parts: tuple[Component, ...] = (
    CostamereRecovery(scaffold=ilk, pump=serca, pln=monomer, bound=bound, kinase=free,
                      product=marked, ca=calcium, lumen=stored, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=bound).named("ilk_serca_pln_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U}

"""A paused mammalian monosome pulse diverts UBE2D from RPS3 marking.

O95628. PMC7615087 supports eS7 ubiquitination by CNOT4 and
recruitment of CCR4-NOT at vacant ribosomal E sites. PMID 11823428
supports UbcH5B interaction. Use the cytosolic UBE2D pool as proxy.
This separate monosome pulse excludes nuclear RPS7 and collided 80S
sets. Compare RNF10 transfer at fixed half-mer and Ub input. Stop at
modified ribosomes without inferring RNA decay or completion.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MonosomeRecognition(Component):
    source = (
        "Assume one accessible CNOT4 per presented monosome with "
        "permissive CNOT3. Borrow the FEM1A 1 T unit encounter and "
        "transfer scales and 2 T residence. Track only first eS7 mark."
    )
    ligase: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=capture * ligase * paused,
                 per_cycle=[move(1, paused, bound), spend(1, ligase)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, paused), form(1, ligase)])
    tag = cycle(rate=transfer * bound * loaded,
                per_cycle=[move(1, bound, modified), move(1, loaded, discharged), form(1, ligase)],
                publish_extent=True)


active = cell.stock(cytosol, "available_cnot4", U)
paused = cell.stock(cytosol, "vacant_e_site_monosome", U)
bound = cell.stock(cytosol, "cnot4_bound_monosome", U)
modified = cell.stock(cytosol, "es7_ub_monosome", U)
route = MonosomeRecognition(ligase=active, paused=paused, bound=bound, loaded=charged,
                            discharged=e2, modified=modified)
parts: tuple[Component, ...] = (
    route, Access(pool=active).named("cnot4_access"), Access(pool=bound).named("cnot4_bound_access"),
    synthesis(active, 0.05 * U / T, source="Match illustrative RNF10 supply."),
    degradation(active, 0.05 / T, source="Borrow 20 T RNF10 lifetime for free ligase."),
)
# Paused + bound + modified closed. Modified holds one ubiquitin.
start: dict[Stock, Quantity] = {active: 1 * U, paused: 0 * U, bound: 0 * U, modified: 0 * U}

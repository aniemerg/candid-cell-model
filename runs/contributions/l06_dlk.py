"""At fixed resting MKK7 compare MLK3 access and JNK priming
with increasing DLK. Bound counts once for each kinase. Productive
release retains two phosphates on the existing active MKK7.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_mlk3 import resting, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DlkEncounter(Component):
    source = (
        "Q12852, PMID 10187804 DLK association and activation of MKK7 "
        "in vitro, neuronal localization in rat. Assume human cytosolic "
        "access to MKK7 only. One competent DLK unit per encounter. "
        "Assume unit recruitment, equal dissociation and completion at "
        "unit ATP. Borrow MLK3 lumped double transfer and 2 T time. "
        "Only free DLK retires during this pulse."
    )
    kinase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    recruit = cycle(rate=binding * kinase * substrate,
                    per_cycle=[move(1, substrate, bound), spend(1, kinase)])
    abort = cycle(rate=off * bound, per_cycle=[move(1, bound, substrate), form(1, kinase)])
    complete = cycle(rate=turnover * bound * atp,
                     per_cycle=[move(1, bound, product), form(1, kinase), move(2, atp, adp)],
                     publish_extent=True)


dlk = cell.stock(cytosol, "active_map3k12", U)
bound = cell.stock(cytosol, "dlk_mkk7", U)
# Newly supplied MAP3K12 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_map3k12
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as map3k12_location
from runs.nuclear_inventory import cell as map3k12_inventory
from runs.contributions.l09_turnover import Access as map3k12_access
map3k12_unloaded = map3k12_inventory.stock(map3k12_location, "map3k12_unloaded", U)
map3k12_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    DlkEncounter(kinase=dlk, substrate=resting, bound=bound, product=active, atp=atp_c, adp=adp_c),
    Access(pool=dlk).named("dlk_access"),
    synthesis(map3k12_unloaded, 0 * U / T, source="Optional active DLK cohort."),
    degradation(map3k12_unloaded, map3k12_retirement, source="Match 10 T MLK3 lifetime."),
)
start: dict[Stock, Quantity] = {dlk: 0 * U, bound: 0 * U}
start[map3k12_unloaded] = 0 * U
parts = (*parts,
    map3k12_access(pool=map3k12_unloaded).named("bl_map3k12_unloaded_access"),
)

"""P55789 long mitochondrial isoform. Track the final TIM9 disulfide.

PMID 22224850 describes two electrons from MIA40 via ALR to two
cytochrome c molecules. Include competing O2-dependent
peroxide formation (RHEA:59116). No proton pumping by GFER. Reduced
cytochrome c feeds complex IV. Matrix indexes the IMS-facing stocks
as in l10_respiration. Each input set includes one folding TIM9 with
one remaining disulfide and all remaining partners for one effective
TIM9/10 slot. Assume rapid assembly following oxidation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, spend, move, parameter, proportional, reads_amount, share
from runs.contributions.l10_maoa import oxygen, cytosolic
from runs.contributions.l09_turnover import Access
from runs.contributions.l03_timm9 import slots
from runs.contributions.l10_respiration import oxidized_c, reduced_c
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mia40Relay(Component):
    source = (
        "Assume 1/T TIM9 oxidation at unit oxidized MIA40. Active GFER "
        "counts FAD-loaded catalytic equivalents in dimers. Lump the two "
        "one-electron transfers into a turnover linear in ferricytochrome "
        "c, 1/T at 4 U acceptor and unit GFER. Allow two pools per T."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    ferric: Stock = reads_amount(U)
    ferrous: Stock = reads_amount(U)
    exchange = parameter(1 / (U * T), nonnegative=True)
    activity = parameter(0.25 / (U * U * T), nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ferric, capacity=limit * ferric, grant=proportional)
    fold = cycle(rate=exchange * oxidized * incoming,
                 per_cycle=[move(1, oxidized, reduced), move(1, incoming, ready)],
                 publish_extent=True)
    recharge = cycle(rate=activity * enzyme * reduced * ferric,
                     per_cycle=[move(1, reduced, oxidized), move(2, ferric, ferrous)],
                     publish_extent=True)


class RelayOxidase(Component):
    source = (
        "PMID 15683237 human short ALR, artificial dithiol in vitro, "
        "about 100-fold preference for cytochrome c over O2. Transfer "
        "only this ratio to long GFER at matched effective U in the "
        "dilute regime. Assume rapid outer membrane exchange with "
        "cytosolic O2 and peroxide. No cytochrome c credit here."
    )
    catalyst: Stock = reads_amount(U)
    dithiol: Stock = reads_amount(U)
    disulfide: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.0025 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * catalyst * dithiol * acceptor,
                    per_cycle=[move(1, dithiol, disulfide), spend(1, acceptor),
                               form(1, peroxide)], publish_extent=True)


active = cell.stock(matrix, "ims_active_gfer", U)
oxidized = cell.stock(matrix, "ims_oxidized_chchd4", U)
reduced = cell.stock(matrix, "ims_reduced_chchd4", U)
incoming = cell.stock(matrix, "ims_timm9_final_thiol_pair_sets", U)
parts: tuple[Component, ...] = (
    Access(pool=reduced).named("chchd4_recharge_access"),
    RelayOxidase(catalyst=active, dithiol=reduced, disulfide=oxidized,
                 acceptor=oxygen, peroxide=cytosolic),
    Mia40Relay(enzyme=active, oxidized=oxidized, reduced=reduced, incoming=incoming,
               ready=slots, ferric=oxidized_c, ferrous=reduced_c),
    synthesis(active, 0.05 * U / T, source="Assume steady delivery of 1 U active GFER."),
    degradation(active, 0.05 / T, source="Assume mean lifetime 20 T beyond folding pulse."),
)
# Closed MIA40 cohort, smaller than 1 U of client to expose recycling.
start: dict[Stock, Quantity] = {
    active: 1 * U, oxidized: 0.25 * U, reduced: 0 * U, incoming: 0 * U,
}

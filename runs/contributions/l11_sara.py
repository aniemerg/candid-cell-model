"""ZFYVE9 recruits SMAD2 to PI3P endosomes for TGFBR1 release.
Compare RBPMS-sensitive import with surface signaling still available.
Count one lipid and one SARA throughout docked, loaded and signaling,
one unmarked SMAD2 in loaded and signaling, one receptor in signaling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active, smad2, dual, atp_c, adp_c
from runs.contributions.l11_inpp4a import product
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndosomalPresentation(Component):
    source = (
        "O95405 PMID 11877415 FYVE-dependent localization, PMID 9865696 "
        "SMAD2 recruitment and phosphorylation-dependent release. Retain "
        "the existing parallel surface route. Assume "
        "one limiting PI3P per SARA, rapid active receptor uptake upon "
        "engagement with loaded scaffold, immediate recycling on release "
        "and protection from surface retirement until then. Borrow "
        "TGFBR1 pairing 1/(U T), 2 T stays, two transfers at half the "
        "single-site rate at unit ATP. Stable scaffold during this pulse."
    )
    free: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    signaling: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=association * lipid * free, per_cycle=[move(1, free, docked), spend(1, lipid)])
    detach = cycle(rate=escape * docked, per_cycle=[move(1, docked, free), form(1, lipid)])
    bind = cycle(rate=association * client * docked, per_cycle=[move(1, docked, loaded), spend(1, client)])
    leave = cycle(rate=escape * loaded, per_cycle=[move(1, loaded, docked), form(1, client)])
    capture = cycle(rate=association * receptor * loaded,
                    per_cycle=[move(1, loaded, signaling), spend(1, receptor)])
    activate = cycle(rate=transfer * signaling * donor,
                     per_cycle=[move(1, signaling, docked), form(1, modified), form(1, receptor),
                                move(2, donor, spent)], publish_extent=True)


free, docked, loaded, signaling = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_zfyve9", "early_pi3p_sara", "early_pi3p_sara_smad2", "early_pi3p_sara_smad2_tgfbr1",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=docked).named("sara_detach_or_bind"),
    Access(pool=loaded).named("sara_release_or_present"),
    EndosomalPresentation(free=free, lipid=product, docked=docked, client=smad2, loaded=loaded,
                          receptor=active, signaling=signaling, modified=dual, donor=atp_c, spent=adp_c).named("sara_endosomalpresentation"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

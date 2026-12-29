"""An ER luminal ERO1B pulse competes with ERdj5 for reducing equivalents.

Q86YB8 RHEA:17357. PMID 21091435 recombinant human Ero1beta favors
PDI oxidation via its a-prime domain. Represent one such site per
accessible PDI. Follow the GSH-reducible subset, leaving other protein
clients unresolved. doi:10.1089/ars.2009.2466 summarizes isolated PDI
domain reduction by GSH around 200 per molar per second at pH 7.4.
Use the reaction order only. Assume rapid oxygen equilibration as in
PLOD3, a retained FAD cofactor and no peroxide clearance in this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_erp18 import gsh, gssg
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalOxidation(Component):
    source = (
        "Illustrative 1/T oxidation at unit oxygen and enzyme. Use "
        "ERp18 GSH scale with rapid second thiol exchange. Resolve "
        "active ERO1B only, ignoring activation feedback."
    )
    active: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    gsh: Stock = reads_amount(U)
    gssg: Stock = reads_amount(U)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    reduction = parameter(0.5 / (U * T), nonnegative=True)
    oxidize = cycle(rate=oxidation * active * reduced * oxygen,
                    per_cycle=[move(1, reduced, oxidized), move(1, oxygen, peroxide)], publish_extent=True)
    regenerate = cycle(rate=reduction * oxidized * gsh,
                       per_cycle=[move(1, oxidized, reduced), spend(2, gsh), form(1, gssg)],
                       publish_extent=True)


active = cell.stock(cytosol, "er_active_ero1b", U)
reduced = cell.stock(cytosol, "er_reduced_pdia1", U)
oxidized = cell.stock(cytosol, "er_oxidized_pdia1", U)
peroxide = cell.stock(cytosol, "er_hydrogen_peroxide", U)
route = LuminalOxidation(active=active, reduced=reduced, oxidized=oxidized, oxygen=oxygen,
                         peroxide=peroxide, gsh=gsh, gssg=gssg)
parts: tuple[Component, ...] = (
    route,
    # QSOX1 in l09_qsox1_pdi oxidizes the same reduced sites as ERO1B here.
    Access(pool=reduced).named("er_reduced_pdia1_access"),
    synthesis(active, 0 * U / T, source="Optional ERO1B-positive context."),
    degradation(active, 0.1 / T, source="Borrow illustrative ERp18 lifetime."),
    synthesis(reduced, 0.1 * U / T, source="Assume entry of reduced sites at steady unit total."),
    *(degradation(site, 0.1 / T, source="Common 10 T lifetime independent of redox state.")
      for site in (reduced, oxidized)),
)
# Compare ERdj5 delivery at fixed client input across ERO1B supply.
# GSH + 2 GSSG stays fixed. One peroxide forms per new PDI disulfide.
start: dict[Stock, Quantity] = {active: 0 * U, reduced: 1 * U, oxidized: 0 * U, peroxide: 0 * U}

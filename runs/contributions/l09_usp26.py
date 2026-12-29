"""Q9BXU7. doi:10.15252/embr.201643270 supports USP26-dependent
removal of degradative K48 chains from SMAD7 in cell models. Assume
an accessible cytosolic enzyme pulse and an eligible K48 tag on
l09_axin1 cargo. Specific reversal of the Arkadia reaction is a
transfer assumption. Compare TGFBR1 inhibition at fixed Axin and
receptor. Each rescued SMAD7 leaves one package of released ubiquitin
material. No automatic recharging of the donor.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_axin1 import smad7, tagged
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RescueSMAD7(Component):
    source = (
        "Assume complete deconjugation in one encounter before "
        "proteasome capture. Use a 1 T mean delay at unit enzyme "
        "to compete with delivery. Buffer water. Count packages "
        "because chain lengths and cleavage products are unresolved."
    )
    enzyme: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    restored: Stock = reads_amount(U)
    material: Stock = reads_amount(U)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    rescue = cycle(rate=cleavage * enzyme * client,
                   per_cycle=[move(1, client, restored), form(1, material)], publish_extent=True)


enzyme = cell.stock(cytosol, "smad7_accessible_usp26", U)
material = cell.stock(cytosol, "smad7_detached_ubiquitin_packages", U)
parts: tuple[Component, ...] = (
    Access(pool=tagged).named("tagged_smad7_access"),
    RescueSMAD7(enzyme=enzyme, client=tagged, restored=smad7, material=material),
    synthesis(enzyme, 0 * U / T, source="Optional USP26 pulse, no inferred induction."),
    degradation(enzyme, 0.1 / T, source="Borrow 10 T RNF111 lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U, material: 0 * U}

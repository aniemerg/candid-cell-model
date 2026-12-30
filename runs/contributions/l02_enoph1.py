"""Methionine salvage from a selected cytosolic diketo phosphate pulse.

Q9UHY7 GO:0043874 (IEA), 744906 (IDA). Combine enolization and
phosphate release into one step. UniProt Q9BV57 catalytic activity
(by similarity) distinguishes the iron ADI1 branch. Count one formate
and one 2-keto-4-methylthiobutyrate per oxygenated acireductone.
No automatic conversion to methionine or alternative metal chemistry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_maoa import oxygen
from runs.contributions.l05_lss import formate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AcireductoneSupply(Component):
    source = (
        "Assume sequential forward steps with matched 1/T fractional "
        "rates at unit active proteins and oxygen. Water buffered."
    )
    synthase: Stock = reads_amount(U)
    iron: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    oxidant: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    one_carbon: Stock = reads_amount(U)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    oxidation = parameter(1 / (U * U * T), nonnegative=True)
    produce = cycle(rate=hydrolysis * synthase * precursor,
                    per_cycle=[move(1, precursor, intermediate), form(1, pi)])
    split = cycle(rate=oxidation * iron * intermediate * oxidant,
                  per_cycle=[spend(1, intermediate), spend(1, oxidant),
                             form(1, product), form(1, one_carbon)], publish_extent=True)


enzyme, iron, precursor, intermediate, product = (
    cell.stock(cytosol, name, U) for name in
    ("active_enoph1", "iron_adi1", "methylthiopentyl_diketo_phosphate", "acireductone", "kmtb")
)
route = AcireductoneSupply(synthase=enzyme, iron=iron, precursor=precursor, intermediate=intermediate,
                           pi=phosphate_c, oxidant=oxygen, product=product, one_carbon=formate)
parts: tuple[Component, ...] = (route,) + tuple(
    part for stock in (enzyme, iron)
    for part in (synthesis(stock, 0.1 * U / T, source="Balanced active supply at 1 U."),
                 degradation(stock, 0.1 / T, source="Assume 10 T lifetime."))
)
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, iron: 1 * U, precursor: 0 * U, intermediate: 0 * U, product: 0 * U,
}


# ENOPH1 (UniProt Q9UHY7, RHEA:21700) supplies the cytosol pool read by AcireductoneSupply.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_enoph1 = measured_lifetime("ENOPH1", enzyme)
parts = life_enoph1.renew(parts)
start.update(life_enoph1.start)
expression_birth = expression_sources.replace_supply(
    parts, "ENOPH1", life_enoph1.arrival, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

"""Surface GalCer is a separate dietary cohort from ER and Golgi GalCer.

Follow one sugar through substrate, apical galactose and cytosolic galactose.
Each cleavage leaves one ceramide outside. With ongoing GBA3 hydrolysis,
subtract its galactose input before attributing cytosolic gains to SGLT1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_gba3 import galactose
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_sglt1 import active as sglt1, SodiumGlucoseTransport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class BrushBorderHydrolysis(Component):
    source = (
        "P09848 rows 149090-91 ISS. AJCN S0002-9165(22)01176-5 discusses "
        "dietary glycolipids at the glycosylceramidase site. Assume exposed "
        "beta-GalCer accessible to human LCT with water buffered. Choose "
        "0.5/T at unit enzyme to match the shared transporter scale."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    cleave = cycle(rate=activity * enzyme * substrate,
                   per_cycle=[spend(1, substrate), form(1, sugar), form(1, lipid)],
                   publish_extent=True)


lct = cell.stock(cytosol, "brush_border_lct", U)
substrate = cell.stock(cytosol, "apical_galcer", U)
sugar = cell.stock(cytosol, "apical_galactose", U)
lipid = cell.stock(cytosol, "apical_ceramide", U)
reaction = BrushBorderHydrolysis(enzyme=lct, substrate=substrate, sugar=sugar, lipid=lipid)
# P13866 transports galactose. Borrow the 2 Na and 0.05/(U³ T) glucose
# approximation in the dilute limit, without independent carrier synthesis.
uptake = SodiumGlucoseTransport(active=sglt1, na_i=sodium_in, na_o=sodium_out,
                                inside=galactose, bath=sugar).named("sglt1_galactose")
supply = synthesis(lct, 0.1 * U / T, source="Assume insertion balancing 1 U apical enzyme.")
loss = degradation(lct, 0.1 / T, source="Borrow SGLT1 10 T surface lifetime.")
parts: tuple[Component, ...] = (reaction, uptake, supply, loss)
start: dict[Stock, Quantity] = {lct: 1 * U, substrate: 0 * U, sugar: 0 * U, lipid: 0 * U}

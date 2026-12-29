"""MAR04681 RHEA:19718. Mammalian trace amine review
doi:10.1111/j.1471-4159.2004.02501.x supports DDC and preferential
MAO-B turnover. Assume a conditional outer membrane MAO-B cohort,
with access to cytosolic substrates. At matched Phe entry compare
phenylacetate delivery and aminoacylation. One CO2 per C9 substrate,
one ammonium per aldehyde, and one peroxide per reoxidized site.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_spr import phe
from runs.contributions.l09_ddc import SerotoninFormation, active, gas
from runs.contributions.l10_maoa import MonoamineTurnover, oxygen, ammonium, cytosolic
from runs.contributions.l10_phenylacetate import aldehyde
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PhenethylamineFormation(SerotoninFormation):
    source = "Assume trace DDC branch at 0.01/(U T) as for tryptamine under dilute loading."


class PhenethylamineClearance(MonoamineTurnover):
    source = "Borrow MAO-A flavin half-reaction rates and resting-site allocation for MAO-B."


amine = cell.stock(cytosol, "phenethylamine", U)
resting = cell.stock(cytosol, "outer_membrane_maob_fad", U)
reduced = cell.stock(cytosol, "outer_membrane_maob_fadh2", U)
parts: tuple[Component, ...] = (
    PhenethylamineFormation(enzyme=active, precursor=phe, amine=amine,
                            carbon=gas, activity=0.01 / (U * T)),
    PhenethylamineClearance(resting=resting, reduced=reduced, amine=amine,
                            aldehyde=aldehyde, nitrogen=ammonium, oxygen=oxygen,
                            peroxide=cytosolic),
    synthesis(resting, 0 * U / T, source="Optional delivery of FAD-loaded MAO-B."),
    degradation(resting, 0.1 / T, source="Borrow MAO-A 10 T resting lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (amine, resting, reduced)}

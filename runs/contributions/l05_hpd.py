"""Human-GEM MAR06768 TAT product partition. P32754 RHEA:16189
PMIDs 10942115 and 1339442 support oxidative decarboxylation to
homogentisate. Use Fe(II)-loaded cytosolic HPD sites. The competing
l03_hpdl pulse accesses the same 4-hydroxyphenylpyruvate directly,
while matrix GOT2 has its own product. Leave iron loading implicit.

Vary HPD input at equal TAT, tyrosine and 2-oxoglutarate supply.
Compare hydroxybenzoate delivery to COQ2 and reverse TAT flux. One
C9 substrate plus one O2 gives C8 homogentisate plus one CO2. Retain
homogentisate over the short pulse and count both aromatic branches.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_tat import hpp
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HomogentisateFormation(Component):
    source = (
        "P32754 kcat 2/s in vitro cannot calibrate T. Choose apparent "
        "1 U half responses and 2/T saturation for 0.5 U/T at unit "
        "inputs matching forward TAT. Assume separable O2 dependence."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    turnover = parameter(2 / T, nonnegative=True)
    oxidize = cycle(
        rate=turnover * active * substrate / (1 * U + substrate) * oxygen / (1 * U + oxygen),
        per_cycle=[move(1, substrate, acid), spend(1, oxygen), form(1, gas)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_hpd_sites", U)
acid = cell.stock(cytosol, "homogentisate", U)
parts: tuple[Component, ...] = (
    HomogentisateFormation(active=active, substrate=hpp, oxygen=oxygen, acid=acid, gas=gas),
    synthesis(active, 0 * U / T, source="Conditional mature HPD supply initially off."),
    degradation(active, 0.05 / T, source="Assume 20 T active lifetime over the TAT pulse."),
)
start: dict[Stock, Quantity] = {active: 0 * U, acid: 0 * U}

"""HAO2 oxidation in the same peroxisome as catalase and ACOX2.

Q9NYQ3 IDA 723780, 723790 and IEA 723782. PMID 10777549 supports
long-chain 2-hydroxypalmitate for human HAOX2. Follow the S form
specified by RHEA:16789. Keep it separate from the FA2H product:
PMID 22517924 supports R stereoselectivity of mammalian FA2H.
No racemization or transport of that ER cohort is inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_catalase import peroxisome, oxygen, peroxide
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HydroxyAcidOxidation(Component):
    source = (
        "Assume rapid reoxidation of bound FMN by O2 and retain the "
        "holoenzyme. Debit one oxygen per two-electron transfer to H2O2. "
        "Assume 0.5/T per acid at unit enzyme and oxygen, matching the "
        "illustrative FA2H conversion scale. Use shared oxygen allocation "
        "and peroxide removal. Only HAO2 extent identifies this source."
    )
    enzyme: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    oxidize = cycle(
        rate=activity * enzyme * reduced * oxygen,
        per_cycle=[spend(1, reduced), spend(1, oxygen), form(1, oxidized), form(1, peroxide)],
        publish_extent=True,
    )


active = cell.stock(peroxisome, "fmn_hao2", U)
substrate = cell.stock(peroxisome, "s_2_hydroxypalmitate", U)
product = cell.stock(peroxisome, "2_oxopalmitate", U)
reaction = HydroxyAcidOxidation(enzyme=active, reduced=substrate, oxidized=product,
                               oxygen=oxygen, peroxide=peroxide)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(active, 0.05 * U / T, source="Assume delivery and FMN loading balance 1 U."),
    degradation(active, 0.05 / T, source="Borrow 20 T lifetime from peroxisomal ACOX2."),
)
# Supply the selected S-substrate to initiate turnover.
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, product: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l12_hao2_active_access"),
)

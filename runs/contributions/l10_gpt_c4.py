"""At matched CTH input compare LDH-B4 C4 reduction and NADH use
across PNPO loading. ALT1 can transfer amino nitrogen from glutamate
to 2-oxobutyrate, retaining one C5 skeleton in AKG and one C4 skeleton
in L-2-aminobutyrate. This amino acid is distinct from GABA.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_pnpo import glutamate, holo, keto
from runs.contributions.l06_cth import ketoacid
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FourCarbonTransamination(Component):
    source = (
        "Human-GEM MAR06970 P24298 RHEA:70226. PMID 6820415 supports "
        "human 2-aminobutyrate utilization, not isoform kinetics. "
        "Assume a minor GPT substrate pair with one tenth the dilute "
        "coefficients of l03_gpt in both directions. Reuse holo sites. "
        "Hepatocyte total 323000 copies/cell PMID 35579278 includes "
        "an unknown fraction without PLP."
    )
    enzyme: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    akg: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * T), nonnegative=True)
    donate = cycle(
        rate=activity * enzyme * amino * akg,
        per_cycle=[move(1, amino, acid), move(1, akg, glutamate)], publish_extent=True,
    )
    accept = cycle(
        rate=activity * enzyme * glutamate * acid,
        per_cycle=[move(1, acid, amino), move(1, glutamate, akg)], publish_extent=True,
    )


amino = cell.stock(cytosol, "l_2_aminobutyrate", U)
route = FourCarbonTransamination(enzyme=holo, glutamate=glutamate, akg=keto, acid=ketoacid, amino=amino)
parts: tuple[Component, ...] = (route, Access(pool=ketoacid).named("cytosolic_2_oxobutyrate_access"))
start: dict[Stock, Quantity] = {amino: 0 * U}

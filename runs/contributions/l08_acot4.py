"""Follow one round of peroxisomal shortening with limited free CoA.

Q8N9L9 GO:0004778 and RHEA:11516. Add a separate succinyl-CoA pulse
to the straight-chain ACOX1 cohort and compare accumulation of the
HSD17B4 keto product. Each hydrolysis supplies one local CoA, present
either free or as one additional thioester after thiolysis. No exchange
with mitochondrial succinyl-CoA or cytosolic CoA.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_hsd17b4 import keto
from runs.contributions.l05_catalase import peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PeroxisomalCoARecovery(Component):
    source = (
        "LIPID MAPS LMP001723 human ACOT4 succinyl-CoA Km 14 µM. "
        "Assume 100 µM/U locally and 1/T maximal activity per enzyme. "
        "Ignore other ACOT4 substrates, buffer water and H+. Assume "
        "forward ACAA1 cleavage (EC 2.3.1.16) of straight-chain keto "
        "esters with the HSD17B4 oxidation rate scale at unit inputs."
    )
    thioesterase: Stock = reads_amount(U)
    thiolase: Stock = reads_amount(U)
    succinyl: Stock = reads_amount(U)
    succinate: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    shortened: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    km = parameter(0.14 * U, within=(0.001, 1000))
    hydrolysis = parameter(1 / T, nonnegative=True)
    cleavage = parameter(1 / (U * U * T), nonnegative=True)
    release = cycle(
        rate=hydrolysis * thioesterase * succinyl / (km + succinyl),
        per_cycle=[move(1, succinyl, succinate), form(1, coa)], publish_extent=True,
    )
    shorten = cycle(
        rate=cleavage * thiolase * keto * coa,
        per_cycle=[move(1, keto, acetyl), move(1, coa, shortened)], publish_extent=True,
    )


acot4 = cell.stock(peroxisome, "active_acot4", U)
acaa1 = cell.stock(peroxisome, "active_acaa1", U)
succinyl = cell.stock(peroxisome, "succinyl_coa", U)
succinate = cell.stock(peroxisome, "succinate", U)
coa = cell.stock(peroxisome, "coa", U)
shortened = cell.stock(peroxisome, "shortened_acyl_coa", U)
acetyl = cell.stock(peroxisome, "acetyl_coa", U)
reaction = PeroxisomalCoARecovery(thioesterase=acot4, thiolase=acaa1, succinyl=succinyl,
                                  succinate=succinate, coa=coa, keto=keto,
                                  shortened=shortened, acetyl=acetyl)
parts: tuple[Component, ...] = (
    reaction,
    synthesis(acot4, 0.05 * U / T, source="Assume balanced mature ACOT4 import as for HSD17B4."),
    # l08_pts2 supplies ACAA1 through PEX7 and PEX5L.
    *(degradation(e, 0.05 / T, source="Borrow 20 T HSD17B4 lifetime.") for e in (acot4, acaa1)),
)
# Track only the new CoA cohort, with no accessible background assumed.
start: dict[Stock, Quantity] = {
    acot4: 1 * U, acaa1: 1 * U, succinyl: 0 * U, succinate: 0 * U,
    coa: 0 * U, shortened: 0 * U, acetyl: 0 * U,
}

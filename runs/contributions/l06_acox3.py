"""At fixed AMACR and oxygen vary ACOX3. Compare ACOX2 use of
the same 2S substrate and catalase turnover. One peroxide per enoyl
product. Include both isomers in the conserved acyl-CoA total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l06_amacr import s, enoyl, oxygen, peroxide, peroxisome
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PristanoylOxidase(Component):
    source = (
        "O15254 RHEA:38959 PMID 29287774 human branched substrate "
        "oxidation by ACOX3 and ACOX2. Assume common 2S specificity "
        "and ACOX2 dilute rate, bound flavin regenerated each turnover. "
        "Omit bile acid substrates."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    oxidize = cycle(rate=activity * enzyme * substrate * gas,
                    per_cycle=[move(1, substrate, product), move(1, gas, peroxide)],
                    publish_extent=True)


active = cell.stock(peroxisome, "active_acox3", U)
# PMID 29449567 Data 2 row 67, nondividing primary human hepatocytes.
# Assume the mature enzyme shares gene-level loss, 10 min/T as in SOD1.
# Total hepatocyte copies give no active fraction.
loss = 0.693147 / (((55.206 + 53.047) / 2) * 6 * T)
parts: tuple[Component, ...] = (
    PristanoylOxidase(enzyme=active, substrate=s, product=enoyl, gas=oxygen, peroxide=peroxide),
    synthesis(active, 0 * U / T, source="Optional mature peroxisomal ACOX3 cohort."),
    degradation(active, loss, source="Hepatocyte half-life proxy with local 6 T/h."),
)
start: dict[Stock, Quantity] = {active: 0 * U}

parts = (*parts, *shared_draws(active))

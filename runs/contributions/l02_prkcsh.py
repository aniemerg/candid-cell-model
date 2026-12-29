"""P14314, PMID 10929008. Assemble glucosidase II in the ER lumen.

Select one GANAB catalytic subunit and one PRKCSH regulatory subunit
per retained heterodimer. doi:10.3390/ijms23137373 discusses retention
and substrate recognition. Only assembled input joins the shared
glycan-processing activity. Free GANAB loss represents exit from
the assembly-competent pool without specifying clearance or activity
on other substrates. Keep existing l06_canx replacement and loss
for assembled units. No inferred PKC action in the lumen.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_canx import enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GlucosidaseAssembly(Component):
    source = "Assume unit encounter as in l02_selenot and stable association through trimming."
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=binding * alpha * beta,
                 per_cycle=[spend(1, alpha), spend(1, beta), form(1, complete)], publish_extent=True)


alpha = cell.stock(cytosol, "er_unpaired_ganab", U)
beta = cell.stock(cytosol, "er_unpaired_prkcsh", U)
# PMID 29449567 hepatocyte PRKCSH 165.68 and 157.484 h. Assume
# mean applies to unpaired beta using l03_slc25a13 10 min/T locally.
loss = 0.693147 / (161.582 * 6 * T)
parts: tuple[Component, ...] = (
    GlucosidaseAssembly(alpha=alpha, beta=beta, complete=enzyme),
    Access(pool=alpha).named("free_ganab_access"),
    Access(pool=beta).named("free_prkcsh_access"),
    synthesis(alpha, 0 * U / T, source="Optional luminal GANAB pulse."),
    synthesis(beta, 0 * U / T, source="Optional luminal PRKCSH pulse."),
    degradation(alpha, 0.1 / T, source="Borrow GANAB:PRKCSH 10 T availability scale."),
    degradation(beta, loss, source="Gene-level hepatic proxy for free PRKCSH only."),
)
# Replace a fraction of initial enzyme with individual proteins and
# compare CANX occupancy on CDH1 and loop clients across beta inputs.
# Each occupied hydrolase holds one alpha and one beta.
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 0 * U}

"""Release matrix CoA from one valine-derived thioester cohort.

R03 Q6NVY1 rows 487230 and 487239 (IDA), 487234 (valine catabolism).
The coupled human HIBCH activity assay described in
https://pmc.ncbi.nlm.nih.gov/articles/PMC5121361/ follows liberated thiol
at 412 nm. Use free CoA appearance as the immediate readout. No extract
activity is converted into an intact matrix rate. Upstream hydration is
outside this pulse. Supply the preformed thioester, with water buffered.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l03_pdk4 import coa
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HIBCHHydrolysis(Component):
    source = (
        "Q6NVY1 GO:0003860. Assume dilute substrate and a 2 T hydrolysis "
        "timescale at unit active HIBCH, comparable to citrate synthase "
        "CoA release. One shared CoA and one C4 acid per turnover."
    )
    enzyme: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=activity * enzyme * ester,
        per_cycle=[spend(1, ester), form(1, acid), form(1, released)],
        publish_extent=True,
    )


active = cell.stock(matrix, "active_hibch", U)
precursor = cell.stock(matrix, "hydroxyisobutyryl_coa", U)
hib = cell.stock(matrix, "hydroxyisobutyrate", U)
hydrolase = HIBCHHydrolysis(enzyme=active, ester=precursor, acid=hib, released=coa)
# Measured: non-dividing primary human hepatocyte HIBCH half-lives 248.772
# and 278.416 h (Mathieson et al., PMID 29449567, row 1999, gene-level).
# Mean on a 10 min per T clock, replacing a borrowed 20 T lifetime.
rate = 0.693147 / (263.594 * 6 * T)
supply = synthesis(active, rate * (1 * U), source="Assume steady active HIBCH arrival after import.")
loss = degradation(active, rate, source="Measured hepatocyte half-life, PMID 29449567 row 1999.")
parts: tuple[Component, ...] = (hydrolase, supply, loss)
# Synthetic ester pulse equal to the initial free matrix CoA pool.
start: dict[Stock, Quantity] = {active: 1 * U, precursor: 1 * U, hib: 0 * U}


# HIBCH (UniProt Q6NVY1, RHEA:20888) supplies the matrix pool read by HIBCHHydrolysis.
# Reviewed human UniProtKB 2026_04 flags a transit peptide and mitochondrial location.
# Assume shared TOM, TIM23-PAM and MPP delivery to the matrix. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "HIBCH", active, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

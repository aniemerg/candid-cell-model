"""RRP1-assisted separation of the two coding regions of pre-rRNA.

P56182 GO:0005730 and GO:0030688 place RRP1 in the nucleolus and
pre-SSU particles. Human HeLa depletion and rescue, Nucleic Acids Res
43 (2015) 5524, https://academic.oup.com/nar/article/43/11/5524/1175132,
support participation at ITS1 site 2. Treat RRP1 as facilitating access
to the cleavage machinery, without assigning it nuclease activity.

Coarse-grain the route that separates after early 5' processing into
a second exit from post-A1. Other processing orders remain implicit in
basal release. Each exit returns exactly one processome set and one of
each rRNA region. P39019. Human TF-1 measurements (PMC1785147) support RPS19
dependence of 21S processing to 18S-E. Resolve a tenth of this
route at the first counted requirement for RPS19. The encounter
models availability by this stage without assigning its precise
loading time or any nuclease activity. Remaining routes have buffered
RPS19. Assume 1/T processing at 1 U protein. One released spacer
per resolved event. Incorporated protein stays with the subunit.
Use effective supply over a short interval and omit unbound loss,
since hepatocyte bulk half-lives do not resolve this free pool.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import expression_sources
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import proportional, share
from runs.contributions import l05_processome as ss
from runs.nuclear_inventory import nucleus


class SiteTwo(Component):
    source = (
        "P56182 and NAR 43:5524. At 0.25 U RRP1 assume assistance adds "
        "half the basal 1/T rate. Limit combined exits to twice basal."
    )
    factor: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    spacer: Stock = reads_amount(U)
    fraction = parameter(0.1, within=(0, 1))
    processing = parameter(1 / (U * T), nonnegative=True)
    assist = parameter(2 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(post, capacity=ceiling * post, grant=proportional)
    separate = cycle(
        rate=assist * factor * post * (1 - fraction),
        per_cycle=[spend(1, post), form(1, available), form(1, immature), form(1, remainder)],
        publish_extent=True,
    )
    resolve = cycle(
        rate=assist * factor * post * fraction,
        per_cycle=[spend(1, post), form(1, available), form(1, waiting), form(1, remainder)],
        publish_extent=True,
    )
    process = cycle(
        rate=processing * protein * waiting,
        per_cycle=[spend(1, waiting), spend(1, protein), form(1, spacer), form(1, immature)],
        publish_extent=True,
    )


waiting = cell.stock(nucleus, "rps19_dependent_21s", U)
protein = cell.stock(nucleus, "available_rps19", U)
spacer = cell.stock(nucleus, "21s_to_18se_spacer", U)
rrp1 = cell.stock(nucleus, "nucleolar_rrp1", U)
site_two = SiteTwo(factor=rrp1, post=ss.post, available=ss.available,
                   waiting=waiting, protein=protein, spacer=spacer,
                   immature=ss.immature, remainder=ss.remainder)
supply = synthesis(rrp1, 0.025 * U / T, source="Assume steady production and import at 0.25 U.")
loss = degradation(rrp1, 0.1 / T, source="Assume lifetime ten times the basal remodeling time.")
parts: tuple[Component, ...] = (
    supply, loss, site_two,
    synthesis(protein, 0.01 * U / T, source="Assume nuclear supply for 0.01 U 21S per T."),
)
start: dict[Stock, Quantity] = {
    rrp1: 0.25 * U, waiting: 0 * U, protein: 0.25 * U, spacer: 0 * U,
}


# RRP1 (UniProt P56182) supplies the nucleus pool read by SiteTwo.
# Combine folding and nuclear delivery into one effective transit. Count each completed
# chain once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rrp1 = measured_lifetime("RRP1", rrp1)
parts = life_rrp1.renew(parts)
start.update(life_rrp1.start)
expression_birth = expression_sources.replace_supply(
    parts, "RRP1", life_rrp1.arrival, route="nuclear", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

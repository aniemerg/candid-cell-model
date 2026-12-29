"""R-HSA-9762282 and R-HSA-9762246. PMID 28740178, Teo et al.
2017. Select extracellular C-terminal ANGPTL4, canonical CDH11,
p120 and CTNNB1. Restrict the pulse to the alpha-free beta site
in the Reactome input. No inferred release from JUP complexes.
Keep cadherin, p120 and ligand together after CTNNB1 departure.

At fixed beta_site and CTNNA1 vary C-terminal ANGPTL4. Compare
CDH11 alpha recruitment and released CTNNB1 entering the nucleus
or joining CDH1. Count one CTNNB1 per complex until release and
one CDH11 and p120 in both occupied and residual states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l05_cdh11_alpha import beta_site
from runs.contributions.l06_ank3 import beta
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CateninRelease(Component):
    source = "Borrow CDH1 1 T capture at unit ligand and 2 T escape. Assume CTNNB1 leaves at equal hazard."
    ligand: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * ligand * site, per_cycle=[move(1, site, bound), spend(1, ligand)])
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, site), form(1, ligand)])
    liberate = cycle(rate=release * bound, per_cycle=[move(1, bound, residual), form(1, beta)], publish_extent=True)


cang, complexed, residual = (
    cell.stock(cytosol, name, U) for name in (
        "outside_cangptl4", "cangptl4_cdh11_p120_ctnnb1", "cangptl4_cdh11_p120",
    )
)
parts: tuple[Component, ...] = (
    CateninRelease(ligand=cang, site=beta_site, bound=complexed, residual=residual, beta=beta),
    Access(pool=beta_site).named("cdh11_beta_site_access"),
    Access(pool=complexed).named("cangptl4_cdh11_beta_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cang, complexed, residual)}

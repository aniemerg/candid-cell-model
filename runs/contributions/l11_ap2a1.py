"""Vary alpha1 at fixed alpha2 with one limiting sigma2 pulse.
Compare alpha2 completions and DAB2-dependent LDLR capture. Count
one alpha1 in each intermediate. Include both series in chaperone,
sigma2 and mu2 totals. Finished tetramers share one pit inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_ap2a2 import AdaptinAssembly, sigma, mu, beta, aagab, ccdc32
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaOneAssembly(AdaptinAssembly):
    source = (
        "O95782 PMID 23676497 AP2 membership and PMID 26005850 "
        "receptor association. Assign LDLR selection to the existing "
        "DAB2 route without assuming selective alpha1 affinity. "
        "Transfer the AAGAB to CCDC32 handoff of PMC11348294 to "
        "alpha1, using equal assembly kinetics to isolate supply. "
        "PMID 29449567 Data 2 row 250 hepatocyte half-lives 58.267 "
        "and 53.136 h do not determine free chain lifetime in T."
    )


alpha, captured, pair, handed, primed = (
    cell.stock(cytosol, name, U) for name in (
        "available_ap2a1", "aagab_ap2a1", "aagab_ap2a1_sigma",
        "ccdc32_ap2a1_sigma", "ccdc32_ap2a1_sigma_mu",
    )
)
parts: tuple[Component, ...] = (
    AlphaOneAssembly(alpha=alpha, sigma=sigma, mu=mu, beta=beta, first=aagab, second=ccdc32,
                     captured=captured, pair=pair, handed=handed, primed=primed, complete=free),
    Access(pool=alpha).named("ap2a1_assembly_access"),
    synthesis(alpha, 0 * U / T, source="Optional alpha1 pulse."),
    degradation(alpha, 0.1 / T, source="Match free alpha2 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, captured, pair, handed, primed)}


# AP2A1 (UniProt O95782, GO:0050750) supplies the cytosol pool read by AlphaOneAssembly.
# Assume effective cytosolic competence at chain release. Deliver one subunit per chain and
# leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "AP2A1", alpha, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

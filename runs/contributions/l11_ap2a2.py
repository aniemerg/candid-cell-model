"""Compare AP2 pit seeding and AAK1 recruitment with varying
AP2A2 at equal partner supply. Each intermediate contains alpha2.
Sigma2 enters in pair, mu2 in primed and beta2 only at completion.
AAGAB is retained through pair and CCDC32 through primed. Count
one new AP2 per completion in addition to the generic initial pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_gapvd1 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AdaptinAssembly(Component):
    source = (
        "O94973 PMC11348294 mammalian AP2 assembly intermediates. "
        "Select alpha2 and follow sigma2 recruitment, handover, mu2 "
        "and beta2 addition in order. Count effective chaperone sites. "
        "Assume protected complexes and irreversible assembly through "
        "a short pulse, 1 T for each encounter at unit partner supply. "
        "PMID 35579278 EV2 Tab3 row 2772 liver 194000 copies/cell "
        "does not identify available AP2A2 or U. PMID 29449567 Data 2 "
        "row 251 90.189 and 92.44 h do not set unassembled lifetimes."
    )
    alpha: Stock = reads_amount(U)
    sigma: Stock = reads_amount(U)
    mu: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    handed: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=association * first * alpha,
                 per_cycle=[move(1, alpha, captured), spend(1, first)])
    join = cycle(rate=association * captured * sigma,
                 per_cycle=[move(1, captured, pair), spend(1, sigma)])
    handover = cycle(rate=transfer * pair * second,
                     per_cycle=[move(1, pair, handed), spend(1, second), form(1, first)])
    prime = cycle(rate=association * handed * mu,
                  per_cycle=[move(1, handed, primed), spend(1, mu)])
    finish = cycle(rate=association * primed * beta,
                   per_cycle=[move(1, primed, complete), spend(1, beta), form(1, second)],
                   publish_extent=True)


chains = ("ap2a2", "ap2s1", "ap2m1", "ap2b1", "aagab", "ccdc32")
inputs = tuple(cell.stock(cytosol, "available_" + name, U) for name in chains)
alpha, sigma, mu, beta, aagab, ccdc32 = inputs
captured, pair, handed, primed = (
    cell.stock(cytosol, name, U) for name in (
        "aagab_ap2a2", "aagab_ap2a2_sigma", "ccdc32_ap2a2_sigma", "ccdc32_ap2a2_sigma_mu",
    )
)
parts: tuple[Component, ...] = (
    AdaptinAssembly(alpha=alpha, sigma=sigma, mu=mu, beta=beta, first=aagab, second=ccdc32,
                    captured=captured, pair=pair, handed=handed, primed=primed, complete=free),
    *(part for name, protein in zip(chains, inputs) for part in (
        Access(pool=protein).named(name + "_assembly_access"),
        synthesis(protein, 0 * U / T, source="Optional free AP2 assembly cohort."),
        degradation(protein, 0.1 / T, source="Assume ten nominal encounter times of free lifetime."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*inputs, captured, pair, handed, primed)}


# AAGAB (UniProt Q6PD74) supplies the cytosol pool read by AdaptinAssembly.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "AAGAB", aagab, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


# AP2A2 (UniProt O94973, GO:0035615) supplies the cytosol pool read by AdaptinAssembly.
# Delay cytosolic competence by one effective folding step. Deliver one subunit per chain
# and leave partner requirements to the existing reaction.
# The existing zero supply becomes an empty message cohort.
expression_birth_ap2a2 = expression_sources.replace_supply(
    parts, "AP2A2", alpha, route="folding", existing_message=True,
)
parts = expression_birth_ap2a2.parts
start.update(expression_birth_ap2a2.start)


# CCDC32 (UniProt Q9BV29, GO:2000369) supplies the cytosol pool read by AdaptinAssembly.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth_ccdc32 = expression_sources.replace_supply(
    parts, "CCDC32", ccdc32, route="rapid", existing_message=True,
)
parts = expression_birth_ccdc32.parts
start.update(expression_birth_ccdc32.start)

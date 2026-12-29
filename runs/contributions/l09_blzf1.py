"""Q9H2G9. PMID 11739401 places Golgin45 with GRASP55 at medial
Golgi. PMC5314190 proposes promotion of GRASP55 oligomerization
based on the complex structure. Count one GRASP in seed and two in
each bridge. Compare interior cargo at equal GRASP pulse with and
without Golgin45. No diversion of autophagosomal Rab2A. Hepatocyte
total (PMID 35579278 row 8973) leaves active Golgi fraction unknown.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_gorasp2 import mobile, bridges
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class GolginAssembly(Component):
    source = (
        "Assume one Golgin45 site nucleates a pair then dissociates "
        "when a stable trans contact forms. Borrow cisternal encounter "
        "rate 1/(U T) and dissociation 1/T. Larger assemblies unresolved."
    )
    golgin: Stock = reads_amount(U)
    grasp: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    attach = cycle(rate=binding * golgin * grasp,
                   per_cycle=[move(1, golgin, bound), spend(1, grasp)])
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, golgin), form(1, grasp)])
    stack = cycle(rate=pairing * bound * grasp,
                  per_cycle=[move(1, bound, paired), spend(1, grasp), form(1, golgin)],
                  publish_extent=True)


free = cell.stock(cytosol, "cisternal_golgin45", U)
seed = cell.stock(cytosol, "golgin45_grasp55", U)
parts: tuple[Component, ...] = (
    GolginAssembly(golgin=free, grasp=mobile, bound=seed, paired=bridges),
    Access(pool=free).named("cisternal_golgin45_access"),
    Access(pool=seed).named("golgin45_grasp55_access"),
    synthesis(free, 0.1 * U / T, source="Assume replacement of unit Golgi pool over 10 T."),
    degradation(free, 0.1 / T, source="Assume free lifetime ten scaffold residence times."),
)
start: dict[Stock, Quantity] = {free: 1 * U, seed: 0 * U}

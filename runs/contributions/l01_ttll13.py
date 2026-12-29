"""Follow a di-Glu cohort through three single-residue extensions.
Set the separate background spastin junction pulse to zero for tracing.
Count extended, tri, tetra and junctions + ends/2 as alpha sites, weighted
2, 3, 4 and 5 respectively for incorporated glutamate. Cutting leaves
the side chain intact. No additional polymer is made.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l09_spast import junctions
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ttll6 import extended
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LongTailStep(Component):
    source = (
        "A6NNM8 RHEA:60148 PMID 40593606. Select alpha tails by homology. "
        "PMID 20530212 supports efficient severing with long chains. "
        "Approximate five glutamates as a long-chain marker for one "
        "susceptible junction per tracked site in an otherwise permissive "
        "lattice. This threshold and conversion are illustrative. Borrow "
        "TTLL6 basal elongation scale per step in the unsaturated regime. "
        "Buffer protons."
    )
    enzyme: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    extend = cycle(rate=activity * enzyme * tail * glu * atp,
                   per_cycle=[move(1, tail, longer), spend(1, glu),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ttll13", U)
tri = cell.stock(cytosol, "alpha_tubulin_branch_triglu", U)
tetra = cell.stock(cytosol, "alpha_tubulin_branch_tetraglu", U)
parts: tuple[Component, ...] = (
    *(LongTailStep(enzyme=active, tail=a, longer=b, glu=glutamate, atp=atp_c, adp=adp_c,
                   pi=phosphate_c).named(f"ttll13_glu_{i}")
      for i, (a, b) in enumerate(((extended, tri), (tri, tetra), (tetra, junctions)), 3)),
    synthesis(active, 0 * U / T, source="Optional spindle-associated elongase cohort."),
    degradation(active, 0.05 / T, source="Borrow TTLL6 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, tri: 0 * U, tetra: 0 * U}

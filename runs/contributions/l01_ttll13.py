"""Follow a di-Glu cohort through three single-residue extensions.
Set the separate background spastin junction pulse to zero for tracing.
Count extended, tri, tetra and junctions + ends/2 as alpha sites, weighted
2, 3, 4 and 5 respectively for incorporated glutamate. Cutting leaves
the side chain intact. No additional polymer is made.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l08_ttll7 import glutamate
from runs.contributions.l09_spast import junctions
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_ttll6 import extended
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PoleRecruitment(SkaPairing):
    source = (
        "Q494V2 PMID 40593606 HaCaT endogenous interaction and spindle "
        "pole enrichment. Assume one TTLL13 per accessible CFAP100 "
        "site, 1/(U T) capture and 0.5/T escape. Both retained until "
        "release. Compare spastin junction formation at fixed total enzyme."
    )


class LongTailStep(Component):
    source = (
        "A6NNM8 RHEA:60148 PMID 40593606. Select alpha tails by homology. "
        "PMID 20530212 supports efficient severing with long chains. "
        "Approximate five glutamates as a long-chain marker for one "
        "susceptible junction per tracked site in an otherwise permissive "
        "lattice. This threshold and conversion are illustrative. Borrow "
        "TTLL6 basal elongation scale per step in the unsaturated regime. "
        "Buffer protons. Assume twofold higher effective local encounter "
        "when recruited in a dividing keratinocyte. The basal enzyme "
        "term includes CFAP100-independent lattice encounters."
    )
    enzyme: Stock = reads_amount(U)
    localized: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    longer: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * U * U * T), nonnegative=True)
    enrichment = parameter(2, nonnegative=True)
    extend = cycle(rate=activity * (enzyme + enrichment * localized) * tail * glu * atp,
                   per_cycle=[move(1, tail, longer), spend(1, glu),
                              move(1, atp, adp), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_ttll13", U)
pole = cell.stock(cytosol, "pole_cfap100", U)
recruited = cell.stock(cytosol, "pole_cfap100_ttll13", U)
tri = cell.stock(cytosol, "alpha_tubulin_branch_triglu", U)
tetra = cell.stock(cytosol, "alpha_tubulin_branch_tetraglu", U)
# Newly supplied TTLL13 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_ttll13
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as ttll13_location
from runs.nuclear_inventory import cell as ttll13_inventory
from runs.contributions.l09_turnover import Access as ttll13_access
ttll13_unloaded = ttll13_inventory.stock(ttll13_location, "ttll13_unloaded", U)
ttll13_retirement = 0.05 / T

parts: tuple[Component, ...] = (
    Access(pool=active).named("ttll13_access"),
    PoleRecruitment(first=pole, second=active, pair=recruited),
    *(LongTailStep(enzyme=active, localized=recruited, tail=a, longer=b, glu=glutamate, atp=atp_c, adp=adp_c,
                   pi=phosphate_c).named(f"ttll13_glu_{i}")
      for i, (a, b) in enumerate(((extended, tri), (tri, tetra), (tetra, junctions)), 3)),
    synthesis(ttll13_unloaded, 0 * U / T, source="Optional spindle-associated elongase cohort."),
    degradation(ttll13_unloaded, ttll13_retirement, source="Borrow TTLL6 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, tri, tetra, pole, recruited)}
start[ttll13_unloaded] = 0 * U
parts = (*parts,
    ttll13_access(pool=ttll13_unloaded).named("bl_ttll13_unloaded_access"),
)

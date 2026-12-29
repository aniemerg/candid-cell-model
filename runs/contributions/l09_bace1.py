"""Optional native APP cohort in an acidic endomembrane compartment.

P56817 IDA 316514, PMID 10677483. The annotated 15.2 mM apparent
Km at pH 4 for the reference APP substrate is an assay value. Exclude
the 1 mM variant value. No conversion to full-length membrane density.
Use only saturation shape with synthetic half response 0.25 U (the
l09_aph1a NOTCH1 pulse). PMC3374752 supports subsequent C99 processing.
Resolve the C99 route only, with no inference of peptide length or fate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_aph1a import enzyme
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AppProcessing(Component):
    source = (
        "Assume the APH1A membrane pool samples the same compartment "
        "and use its unit encounter scale. At half response, unit BACE1 "
        "gives a 1/T depletion hazard. One-T secretase residence. Assume "
        "one ectodomain and one intracellular domain per completed APP. "
        "Pool subsequent lumenal trimming, buffer water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    secretase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    domain: Stock = reads_amount(U)
    peptides: Stock = reads_amount(U)
    half = parameter(0.25 * U)
    activity = parameter(0.5 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    shed = cycle(rate=activity * enzyme * substrate / (half + substrate),
                 per_cycle=[move(1, substrate, stub), form(1, ectodomain)])
    dock = cycle(rate=binding * stub * secretase,
                 per_cycle=[move(1, stub, bound), spend(1, secretase)])
    cut = cycle(rate=release * bound,
                per_cycle=[move(1, bound, secretase), form(1, domain), form(1, peptides)],
                publish_extent=True)


active = cell.stock(cytosol, "endomembrane_mature_bace1", U)
app = cell.stock(cytosol, "endomembrane_app", U)
shed = cell.stock(cytosol, "lumenal_sapp_beta", U)
stub = cell.stock(cytosol, "endomembrane_app_c99", U)
bound = cell.stock(cytosol, "aph1a_secretase_c99", U)
domain = cell.stock(cytosol, "released_aicd", U)
peptides = cell.stock(cytosol, "lumenal_app_fragment_equivalents", U)
route = AppProcessing(enzyme=active, substrate=app, ectodomain=shed, stub=stub,
                      secretase=enzyme, bound=bound, domain=domain, peptides=peptides)
parts: tuple[Component, ...] = (
    route, Access(pool=enzyme).named("aph1a_secretase_access"),
    # CHRM1 capture in l09_bace1_chrm1 draws on mature BACE1 beside the loss here.
    Access(pool=active).named("l09_endomembrane_bace1_access"),
    synthesis(active, 0.05 * U / T, source="Assume delivery matched to APH1A."),
    degradation(active, 0.1 / T, source="Borrow PS1 complex mean lifetime."),
)
# Compare NICD release with and without APP. Shed = stub + bound + domain.
start: dict[Stock, Quantity] = {
    active: 0.5 * U, app: 0 * U, shed: 0 * U, stub: 0 * U, bound: 0 * U,
    domain: 0 * U, peptides: 0 * U,
}

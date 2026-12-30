"""A finite six-carbon acyl-CoA pulse from late leucine catabolism.

Supply 1 U methylglutaconyl-CoA and compare AUH activity scales. Follow
l03_pdk4.condensation, which returns CoA when consuming acetyl-CoA.
For this route, substrate plus HMG-CoA plus acetoacetate counts the
initial pulse. Each cleavage adds one acetyl-CoA to the common pool.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_pdk4 import acetyl_coa
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixHydration(Component):
    source = (
        "Q13825 rows 411927 (IDA), 411938 (matrix). Human enzyme study "
        "doi:10.1111/j.1742-4658.2006.05218.x supports reversible "
        "(E)-3-methylglutaconyl-CoA to (S)-HMG-CoA hydration. UniProt "
        "P35914 catalytic activity gives matrix lyase products. Assume "
        "buffered water and metal, forward cleavage and low occupancy. "
        "Symmetric hydration coefficients encode a neutral illustrative "
        "bias. At 1 U enzyme, allow 1/T per substrate like other short "
        "assembly pulses. Share HMG-CoA proportionally above 3/T."
    )
    hydratase: Stock = reads_amount(U)
    lyase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    hmg: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    budget = share(hmg, capacity=ceiling * hmg, grant=proportional)
    activity = parameter(1 / (U * T), nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    hydrate = flow(source=precursor, target=hmg, rate=activity * hydratase * precursor, publish_total=True)
    dehydrate = flow(source=hmg, target=precursor, rate=activity * hydratase * hmg, publish_total=True)
    split = cycle(
        rate=cleavage * lyase * hmg,
        per_cycle=[spend(1, hmg), form(1, acetyl), form(1, ketone)],
        publish_extent=True,
    )


auh = cell.stock(matrix, "active_auh", U)
hmgcl = cell.stock(matrix, "active_hmgcl", U)
precursor = cell.stock(matrix, "e_3_methylglutaconyl_coa", U)
hmg = cell.stock(matrix, "s_hmg_coa", U)
acetoacetate = cell.stock(matrix, "acetoacetate", U)
route = MatrixHydration(
    hydratase=auh, lyase=hmgcl, precursor=precursor, hmg=hmg,
    acetyl=acetyl_coa, ketone=acetoacetate,
)
# Measured: non-dividing primary human hepatocyte HMGCL half-lives 206.802
# and 232.116 h (Mathieson et al., PMID 29449567, row 2032, gene-level).
# Mean on a 10 min per T clock. It pools matrix and peroxisomal enzyme.
# AUH has no row there, so it keeps the assumed 10 T.
hmgcl_loss = 0.693147 / (219.459 * 6 * T)
# AUH forms a 6-chain enzyme. Mature AUH counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
auh_assembly = homomer(
    "AUH", matrix, auh, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=2 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q13825 (AUH), RHEA:21536. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route,
    synthesis(auh_assembly.chain, 0.1 * U / T, source="Balanced effective matrix delivery at 1 U."),
    degradation(auh, 0.1 / T, source="Assumed 10 T lifetime as for matrix MRM2."),
    synthesis(hmgcl, hmgcl_loss * (1 * U), source="Balanced effective matrix delivery at 1 U."),
    degradation(hmgcl, hmgcl_loss, source="Measured hepatocyte half-life, PMID 29449567 row 2032."),
    # Drawn by loss here and by disulfide linking in l03_hmgcl_redox.
    Access(pool=hmgcl).named("open_hmgcl_access"),
)
start: dict[Stock, Quantity] = {
    auh: 1 * U, hmgcl: 1 * U, precursor: 0 * U, hmg: 0 * U, acetoacetate: 0 * U,
}


# AUH delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "AUH", auh_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *auh_assembly.parts)
start.update(auh_assembly.start)

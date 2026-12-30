"""Q02338 RHEA:20521 PMID 8679568. Track only R-3-hydroxybutyrate.
Assume competent inner membrane BDH1 in a permissive phospholipid
environment. Borrow the classical 3-hydroxybutyrate dehydrogenase
equilibrium constant 4.93e-9 M at 37 C (Williamson, Lund and Krebs,
Biochem J 103, 1967). At fixed reference pH 7.0 this gives 0.0493
for [acetoacetate][NADH]/([R-3HB][NAD+]). No matrix pH prediction.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_oxidation import nad, nadh
from runs.contributions.l06_auh import acetoacetate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KetoneExchange(Component):
    source = (
        "Dilute reversible approximation with one matrix volume. "
        "Use 1/(U² T) reduction like other unit-input dehydrogenases. "
        "Fix the reverse coefficient by the apparent equilibrium ratio."
    )
    enzyme: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    hydroxy: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    ratio = parameter(0.0493, nonnegative=True)
    reduce = cycle(rate=activity * enzyme * keto * reduced,
                   per_cycle=[move(1, keto, hydroxy), move(1, reduced, oxidized)], publish_extent=True)
    oxidize = cycle(rate=activity * ratio * enzyme * hydroxy * oxidized,
                    per_cycle=[move(1, hydroxy, keto), move(1, oxidized, reduced)], publish_extent=True)


active = cell.stock(matrix, "active_bdh1", U)
hydroxy = cell.stock(matrix, "r_3_hydroxybutyrate", U)
route = KetoneExchange(enzyme=active, keto=acetoacetate, hydroxy=hydroxy,
                       oxidized=nad, reduced=nadh)
# Mathieson PMID 29449567 Data 2 row 508, nondividing hepatocytes
# mean 214.989 and 263.836 h. Use l03_acsf2 local 10 min/T mapping.
loss = 0.693147 / (239.4125 * 6 * T)
# BDH1 forms a 4-chain enzyme. Mature BDH1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
bdh1_assembly = homomer(
    "BDH1", matrix, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q02338 (BDH1), RHEA:20521, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    route, Access(pool=acetoacetate).named("matrix_acetoacetate_access"),
    synthesis(bdh1_assembly.chain, loss * (1 * U), source="Assume unit matrix-facing enzyme."),
    degradation(active, loss, source="Hepatocyte BDH1 proxy above."),
)
# At fixed HMG cleavage input vary NADH availability. Compare C4
# ketone partition, including OXCT2 consumption if that cohort is active.
start: dict[Stock, Quantity] = {active: 1 * U, hydroxy: 0 * U}
parts = (*parts, *bdh1_assembly.parts)
start.update(bdh1_assembly.start)

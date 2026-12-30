"""MAR03376. The Human-GEM 4Z assignment differs from
the 4E product of rat ECH1 (NCBI Gene 1891 summary). Use
the ortholog geometry. PMID 1495956 supports a 2E,5Z to
3,5 to 2,4 branch in mitochondrial extracts with a C8 model.
Assume that a distal 8Z bond on C14 is retained. The existing
linoleate and n6_auxiliary routes supply the 3E,5Z,8Z ester.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l03_acads as ref
from runs.contributions.l03_cis8_split import keto
from runs.contributions.l03_decr1 import DieneReturn, active as decr1, eci1, nadph, nadp
from runs.contributions.l03_eci1_return import DecenoylReturn
from runs.contributions.l03_long_chain import LongHydroxyTransfer, sites
from runs.contributions.l03_n6_auxiliary import shifted, TrieneShift
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EchOneShift(TrieneShift):
    source = (
        "Q13011, select the matrix population. Assume symmetric "
        "0.5/(U T) as for the initial ECI1 exchange. Reuse DECR1 "
        "and reversible ECI1 coefficients from C10 for MAR03377 "
        "and MAR03378, and HADHA from the other C14 isomers. "
        "Buffer protons and water."
    )


active = cell.stock(matrix, "active_ech1", U)
triene = cell.stock(matrix, "trans_2_4_cis_8_c14_coa", U)
three = cell.stock(matrix, "trans_3_cis_8_c14_coa", U)
two = cell.stock(matrix, "trans_2_cis_8_c14_coa", U)
hydroxy = cell.stock(matrix, "hydroxy_3s_cis_8_c14_coa", U)
# Mathieson PMID 29449567 Data 2 row 1362. Use mean human
# hepatocyte half-life (250.323 and 249.525 h) at 10 min/T
# as a proxy. The matrix share of total ECH1 is unknown.
loss = 0.693147 / (249.924 * 6 * T)
# ECH1 forms a 6-chain enzyme. Mature ECH1 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
ech1_assembly = homomer(
    "ECH1", matrix, active, ((1, 1, 2), (1, 2, 3), (3, 3, 6)),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q13011 (ECH1), RHEA:45240, oligomer inferred by similarity. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    EchOneShift(enzyme=active, direct=shifted, shifted=triene),
    Access(pool=triene).named("ech1_c14_access"),
    DieneReturn(reductase=decr1, isomerase=eci1, diene=triene, three=three, two=two,
                donor=nadph, spent=nadp).named("decr1_c14_cis8"),
    DecenoylReturn(enzyme=eci1, two=two, three=three).named("eci1_c14_cis8_return"),
    Access(pool=two).named("eci1_c14_cis8_access"),
    LongHydroxyTransfer(enzyme=sites, enoyl=two, hydroxy=hydroxy, keto=keto,
                        nad=ref.nad, nadh=ref.nadh).named("hadha_c14_cis8"),
    synthesis(ech1_assembly.chain, loss * (1 * U), source="Balance normalized active matrix sites."),
    degradation(active, loss, source="Hepatocyte proxy for ECH1 loss."),
)
# At fixed linoleate, compare ECH1 availability. Each completion
# to cis8 keto draws one NADPH, produces one NADH and retains all
# C14 until HADHB frees C2 and cis6 C12 for another ETF step.
start: dict[Stock, Quantity] = {
    active: 1 * U, triene: 0 * U, three: 0 * U, two: 0 * U, hydroxy: 0 * U,
}
parts = (*parts, *ech1_assembly.parts)
start.update(ech1_assembly.start)

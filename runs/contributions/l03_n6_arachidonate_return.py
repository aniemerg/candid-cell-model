"""MAR03444. Retain the 5Z bond in the immediate product
of LCAD on arachidonoyl-CoA (PMID 10832093). To reach a
conjugated diene require ECI1 and ECH1 as for C14 in l03_ech1.
Use the ortholog 4E assignment (NCBI Gene 1891), distinct from
the 4Z pool in l03_n6_c20. Both converge after DECR1.
Assume the three more distal cis bonds persist. This is a
conditional extrapolation of the C14 pathway (PMID 12397064).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_arachidonoyl import enoyl
from runs.contributions.l03_decr1 import active as decr1, eci1, nadph, nadp
from runs.contributions.l03_ech1 import EchOneShift, active as ech1
from runs.contributions.l03_n6_c20 import three
from runs.contributions.l03_n9_auxiliary import MinorDieneShift
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class C20Reduction(Component):
    source = (
        "Borrow C14 minor diversion and conjugation coefficients "
        "and the unit DECR1 response of the 4Z isomer. Buffer "
        "protons. No estimate of C20 branch fraction in vivo."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    k = parameter(1 / (U * U * T), nonnegative=True)
    # Conditional kinetic update. These terms supersede the dilute or
    # illustrative midpoint assumptions for the named substrates only.
    # DECR1 Q16698, human apparent Km 7.7 uM for NADPH, PMID 15531764.
    # Assume 100 micromolar per U for nadph. Retain the original low-substrate slope.
    apparent_decr1_donor = parameter(0.077 * U, within=(1e-8, 100000))
    reduce = cycle(rate=(k * enzyme * substrate * donor)
                 * apparent_decr1_donor / (apparent_decr1_donor + donor),
                   per_cycle=[move(1, substrate, product), move(1, donor, oxidized)],
                   publish_extent=True)


shifted = cell.stock(matrix, "trans_3_cis_5_8_11_14_c20_coa", U)
conjugated = cell.stock(matrix, "trans_2_4_cis_8_11_14_c20_coa", U)
parts: tuple[Component, ...] = (
    MinorDieneShift(enzyme=eci1, direct=enoyl, shifted=shifted).named("eci1_n6_c20_divert"),
    EchOneShift(enzyme=ech1, direct=shifted, shifted=conjugated).named("ech1_n6_c20"),
    C20Reduction(enzyme=decr1, substrate=conjugated, product=three, donor=nadph, oxidized=nadp).named("n6_arachidonate_return_c20reduction"),
    Access(pool=enoyl).named("n6_c20_hydration_access"),
    Access(pool=shifted).named("n6_c20_shifted_access"),
    Access(pool=conjugated).named("n6_c20_conjugated_access"),
)
# At fixed arachidonate vary NADPH. One reduction redirects C20
# toward gamma-linolenoyl-CoA instead of the C18 tetraene,
# conserving CoA occupancy until thiolysis and costing one NADPH.
start: dict[Stock, Quantity] = {shifted: 0 * U, conjugated: 0 * U}

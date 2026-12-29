"""MAR03234. Preserve LCAD oxidation in l03_oleate_c14.
PMID 12397064 reports over 80 percent direct isomerase
pathway in rat heart mitochondria. Include the minor 3,5
route and its additional NADPH demand as a human hypothesis.
Assume 3E,5Z to 2E,4E conversion as in l03_ech1.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_decr1 import DieneReturn, active as decr1, eci1, nadph, nadp
from runs.contributions.l03_ech1 import EchOneShift, active as ech1
from runs.contributions.l03_long_chain import c14_enoyl
from runs.contributions.l03_oleate_c14 import enoyl
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MinorDieneShift(Component):
    source = (
        "Choose 0.1/T at unit ECI1 against 1/T direct hydration "
        "at unit HADHA. This gives about 9 percent initial diversion "
        "before backflow under equal enzyme amounts. Borrow trans-3 "
        "ECI1 return and ECH1/DECR1 rates from the C14 n6 branch."
    )
    enzyme: Stock = reads_amount(U)
    direct: Stock = reads_amount(U)
    shifted: Stock = reads_amount(U)
    forward = parameter(0.1 / (U * T), nonnegative=True)
    back = parameter(0.5 / (U * T), nonnegative=True)
    divert = flow(source=direct, target=shifted, rate=forward * enzyme * direct, publish_total=True)
    restore = flow(source=shifted, target=direct, rate=back * enzyme * shifted, publish_total=True)


shifted = cell.stock(matrix, "trans_3_cis_5_c14_coa", U)
conjugated = cell.stock(matrix, "trans_2_4_tetradecadienoyl_coa", U)
three = cell.stock(matrix, "trans_3_tetradecenoyl_coa", U)
parts: tuple[Component, ...] = (
    MinorDieneShift(enzyme=eci1, direct=enoyl, shifted=shifted),
    EchOneShift(enzyme=ech1, direct=shifted, shifted=conjugated).named("ech1_n9_c14"),
    DieneReturn(reductase=decr1, isomerase=eci1, diene=conjugated, three=three,
                two=c14_enoyl, donor=nadph, spent=nadp).named("decr1_n9_c14"),
    Access(pool=enoyl).named("direct_n9_c14_access"),
    Access(pool=shifted).named("shifted_n9_c14_access"),
    Access(pool=conjugated).named("conjugated_n9_c14_access"),
)
# With equal LCAD delivery restrict NADPH. Each completed detour
# draws one NADPH and returns C14 to regular hydration. The next
# saturated C12 needs another ETF pair compared with direct ECI1.
start: dict[Stock, Quantity] = {shifted: 0 * U, conjugated: 0 * U, three: 0 * U}

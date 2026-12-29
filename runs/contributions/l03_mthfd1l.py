"""Q6UB35. Human-GEM MAR04340 gives the ligase direction. Meiser
et al. PMC5091358 observed serine-derived formate release in cultured
cells including nontransformed fibroblasts and implicate mitochondrial
reverse synthetase. Retain both directions. MTHFD2L supplies formyl
folate upstream. Omit polyglutamate dependence and buffer H+ and Mg.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_mthfd2l import formyl
from runs.contributions.l03_pdf import carbon
from runs.contributions.l09_dmgdh import thf
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_m, adp_m
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MatrixFormylLigase(Component):
    source = (
        "Assume dilute reversible transfer at the MTHFD2L unit throughput "
        "when all amounts equal 1 U. Neutral equilibrium proxy. Actual "
        "direction depends on both adenylates, phosphate and folate loading."
    )
    enzyme: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ligation = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(1 / (U * U * U * T), nonnegative=True)
    capture = cycle(rate=ligation * enzyme * empty * free * atp,
                    per_cycle=[move(1, empty, loaded), spend(1, free), move(1, atp, adp),
                               form(1, pi)], publish_extent=True)
    overflow = cycle(rate=release * enzyme * loaded * adp * pi,
                     per_cycle=[move(1, loaded, empty), form(1, free), move(1, adp, atp),
                                spend(1, pi)], publish_extent=True)


active = cell.stock(matrix, "active_mthfd1l", U)
parts: tuple[Component, ...] = (
    MatrixFormylLigase(enzyme=active, empty=thf, loaded=formyl, free=carbon,
                       atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=carbon).named("matrix_formate_access"),
    synthesis(active, 0.1 * U / T, source="Assume balanced unit matrix import."),
    degradation(active, 0.1 / T, source="Borrow 10 T mean MTHFD2L lifetime."),
)
# Net release regenerates one THF for SHMT2 per ATP and competes
# with MTFMT for formyl groups. Follow PDF export less formate return.
start: dict[Stock, Quantity] = {active: 1 * U}

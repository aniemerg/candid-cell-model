"""Q6UB35. Human-GEM MAR04340 gives the ligase direction. Meiser
et al. PMC5091358 observed serine-derived formate release in cultured
cells including nontransformed fibroblasts and implicate mitochondrial
reverse synthetase. Retain both directions. MTHFD2L supplies formyl
folate upstream. Omit polyglutamate dependence and buffer H+ and Mg.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs import expression_sources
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
# Mathieson PMID 29449567 Data 2 row 2819, nondividing primary
# hepatocytes. Mean half-life 87.4685 h. Assume 10 min/T locally
# as for CPT2 and approximate competent protein by total turnover.
loss = 0.693147 / (87.4685 * 6 * T)
# MTHFD1L forms a 2-chain enzyme. Mature MTHFD1L counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
mthfd1l_assembly = homomer(
    "MTHFD1L", matrix, active, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q6UB35 (MTHFD1L), RHEA:20221. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    MatrixFormylLigase(enzyme=active, empty=thf, loaded=formyl, free=carbon,
                       atp=atp_m, adp=adp_m, pi=phosphate),
    Access(pool=carbon).named("matrix_formate_access"),
    synthesis(mthfd1l_assembly.chain, loss * (1 * U), source="Assume balanced unit matrix import."),
    degradation(active, loss, source="Hepatocyte MTHFD1L half-life proxy above."),
)
# Net release regenerates one THF for SHMT2 per ATP and competes
# with MTFMT for formyl groups. Follow PDF export less formate return.
start: dict[Stock, Quantity] = {active: 1 * U}


# MTHFD1L delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "MTHFD1L", mthfd1l_assembly.chain, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *mthfd1l_assembly.parts)
start.update(mthfd1l_assembly.start)

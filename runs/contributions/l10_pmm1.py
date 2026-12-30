"""Q92871, RHEA:11140. Optional cytosolic human PMM1.

UniProt cites PMID 16540464 for alpha-mannose 1-phosphate Km 54 µM
and alpha-glucose 1-phosphate Km 7.5 µM. Borrow their ratio only at
common volume with rapid anomer exchange. Choose 1 U for the apparent
glucose midpoint. Assume primed, Mg-bound enzyme and low IMP, excluding
the alternative bisphosphatase regime (PMC2662221). G1P from glycogen
can occupy PMM1 and reduce M1P supply to GMPPB. Each pair conserves
sugar and phosphate separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_ppp1r3e import g1p
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_agl import g6p
from runs.contributions.l12_mpi import one, six
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class HexoseCompetition(Component):
    source = (
        "Assume a shared pocket with equal 1/T maximal forward turnover "
        "and matching affinity within each pair. Use unity M6P/M1P "
        "equilibrium as for PMM2 and 10:1 G6P/G1P as for PGM2."
    )
    enzyme: Stock = reads_amount(U)
    m1: Stock = reads_amount(U)
    m6: Stock = reads_amount(U)
    g1: Stock = reads_amount(U)
    g6: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    weight = parameter(7.5 / 54, nonnegative=True)
    reverse = parameter(0.1, nonnegative=True)
    _scale = turnover * enzyme / (1 * U + g1 + g6 + weight * (m1 + m6))
    mannose = flow(source=m6, target=m1, rate=_scale * weight * m6, publish_total=True)
    return_m = flow(source=m1, target=m6, rate=_scale * weight * m1, publish_total=True)
    glucose = flow(source=g1, target=g6, rate=_scale * g1, publish_total=True)
    return_g = flow(source=g6, target=g1, rate=_scale * reverse * g6, publish_total=True)


active = cell.stock(cytosol, "active_pmm1", U)
shift = HexoseCompetition(enzyme=active, m1=one, m6=six, g1=g1p, g6=g6p)
# PMM1 (UniProt Q92871, RHEA:11140) supplies the cytosol pool read by HexoseCompetition.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# The empty message cohort replaces the optional zero supply. The initial protein is
# unchanged.
expression_birth = expression_sources.supply(
    "PMM1", active, 0 * U / T,
    source='Optional primed PMM1 cohort in the basal comparison.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    shift, Access(pool=g1p).named("glucose_1p_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow PMM2 mean active lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)

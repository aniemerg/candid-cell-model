"""P27986 GO:0005168. Treat TrkA association as recruitment to
a receptor signaling complex. PMC24976 supports NGF-dependent GAB1
phosphorylation and PI3K association in PC12 cells. Borrow this route
for a supplied human NGF-activated TrkA dimer pulse. Resolve PIK3R1
as the p85alpha subunit of the available class IA cohort. Compare
TEK occupancy at fixed PI3K as GAB1 varies. Include docked in both
PI3K and adaptor totals. No new kinase supply for the shared PI3K.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_tek import mobile, pip2, pip3, atp_c, adp_c
from runs.contributions.l12_pdgfra import EffectorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GabSignal(Component):
    source = (
        "Represent GAB1 recruitment and marking by one effective "
        "phosphotyrosine transfer downstream of active TrkA. Immediate "
        "kinase unresolved. Assume membrane retention until pulse end. "
        "Only docked p110 transfers phosphate to PI(4,5)P2. Borrow "
        "TEK transfer scales of 1/T at unit partners and ATP."
    )
    receptor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    lipid: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    priming = parameter(1 / (U * U * T), nonnegative=True)
    conversion = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=priming * receptor * adaptor * atp,
                 per_cycle=[move(1, adaptor, site), move(1, atp, adp)])
    signal = cycle(rate=conversion * docked * lipid * atp,
                   per_cycle=[move(1, lipid, product), move(1, atp, adp)], publish_extent=True)


class GabRecruitment(EffectorBinding):
    source = (
        "Assume one effective p85 binding opportunity per marked "
        "GAB1. Borrow PDGFRA association at 1/(U T) and 2 T residence."
    )


receptor = cell.stock(cytosol, "ngf_active_trka_dimer", U)
adaptor = cell.stock(cytosol, "available_gab1", U)
site = cell.stock(cytosol, "surface_gab1_py", U)
docked = cell.stock(cytosol, "gab1_py_p85alpha_p110", U)
parts: tuple[Component, ...] = (
    GabSignal(receptor=receptor, adaptor=adaptor, site=site, docked=docked,
              lipid=pip2, product=pip3, atp=atp_c, adp=adp_c),
    GabRecruitment(site=site, free=mobile, bound=docked),
    synthesis(receptor, 0 * U / T, source="Only supplied NGF-bound receptor."),
    degradation(receptor, 0.1 / T, source="Assume 10 T active lifetime, five docking times."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (receptor, adaptor, site, docked)}

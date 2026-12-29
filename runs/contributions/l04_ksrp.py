"""Conditional myogenic transcript cohort.

R-HSA-451152 and PMID 16364914 (myoblast differentiation) support
reduced binding by phospho-Thr692 KHSRP. Use the limiting case of
no binding during the pulse. No kinase activation or myogenic RNA
by default. PMID 15175153 supports KSRP recruitment of PARN on ARE
reporters. Assume this decay arm for the susceptible cohort. Count
deadenylation as loss of initiation competence, with subsequent body
decay unresolved. Bound templates pause initiation, committed starts
finish. Total RNA includes free, occupied and inactive messages.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_cap as cap, l10_exchange as energy, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KSRPCapture(cap.CapPartner):
    source = "PMID 15175153. Borrow reversible ARE binding rates from the ZFP36L1 model."


class KSRPControl(Component):
    source = (
        "Pool active cytosolic p38 alpha/beta with Mg buffered. As for AKT, "
        "assume 1 T modification at unit kinase and ATP. Assume 1 T for "
        "PARN recruitment and shortening at unit nuclease, like cap loss."
    )
    kinase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    modify = cycle(
        rate=activity * kinase * factor * atp,
        per_cycle=[spend(1, factor), spend(1, atp), form(1, modified), form(1, adp)],
        publish_extent=True,
    )
    shorten = cycle(
        rate=removal * enzyme * bound,
        per_cycle=[spend(1, bound), form(1, factor), form(1, inactive)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_p38_alpha_beta", U)
factor = cell.stock(cytosol, "available_khsrp", U)
modified = cell.stock(cytosol, "khsrp_pt692", U)
parn = cell.stock(cytosol, "active_parn", U)
message = cell.stock(cytosol, "myogenic_are_templates", U)
bound = cell.stock(cytosol, "khsrp_myogenic_messages", U)
inactive = cell.stock(cytosol, "shortened_myogenic_messages", U)
engaged = cell.stock(cytosol, "myogenic_are_ribosomes", U)
product = cell.stock(cytosol, "myogenic_are_products", U)
parts: tuple[Component, ...] = (
    KSRPCapture(cap=message, partner=factor, occupied=bound),
    cap.CapAccess(cap=factor).named("khsrp_access"),
    cap.CapAccess(cap=bound).named("khsrp_bound_access"),
    KSRPControl(kinase=active, factor=factor, modified=modified, bound=bound,
                enzyme=parn, inactive=inactive, atp=energy.atp_c, adp=energy.adp_c),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=product).named("myogenic_are_translation"),
    synthesis(active, 0 * U / T, source="Pulse only, no sustained activation."),
    degradation(active, 0.1 / T, source="Borrow 10 T active MK2 lifetime."),
    synthesis(parn, 0.1 * U / T, source="Balance unit nuclease stock."),
    degradation(parn, 0.1 / T, source="Assume tenfold longer life than shortening."),
)
start: dict[Stock, Quantity] = {
    active: 0 * U, factor: 0.5 * U, modified: 0 * U, parn: 1 * U, message: 0 * U,
    bound: 0 * U, inactive: 0 * U, engaged: 0 * U, product: 0 * U,
}

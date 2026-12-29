"""PMIDs 17148442 and 25654263. Count cytosolic CKB in dimer
equivalents. One ASB9 binds a dimer. In purified protein assays
ASB9(1-252) showed no observable dissociation and partial inhibition.
Approximate capture by assembled CRL5 as irreversible over the pulse.
Assume one donor package commits the dimer to one effective processing
slot. Count free, occupied, tagged, busy and product dimer equivalents
against existing CKB synthesis and background loss.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_ube2f import active as core
from runs.contributions.l10_creatine import ckb, creatine, phosphocreatine, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AsbCapture(Component):
    source = "Borrow FEM1A 1 T encounter and transfer at unit partner and donor."
    active: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * active * kinase,
                 per_cycle=[move(1, kinase, bound), spend(1, active)])
    tag = cycle(rate=transfer * bound * package,
                per_cycle=[move(1, bound, tagged), spend(1, package), form(1, active)],
                publish_extent=True)


class BoundBuffer(Component):
    source = (
        "Approximate one of two sites accessible until tagging. Apply "
        "half l10_creatine discharge coefficient to both directions "
        "to preserve its apparent equilibrium (PMID 36398, pH 7, 38 C)."
    )
    bound: Stock = reads_amount(U)
    cr: Stock = reads_amount(U)
    pcr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    residual = parameter(0.5 / (U * U * T), nonnegative=True)
    ratio = parameter(166, within=(0.001, 10000))
    store = cycle(rate=residual * bound * cr * atp / ratio,
                  per_cycle=[move(1, cr, pcr), move(1, atp, adp)])
    recover = cycle(rate=residual * bound * pcr * adp,
                    per_cycle=[move(1, pcr, cr), move(1, adp, atp)])


adaptor, module, ligase, occupied, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "available_asb9", "asb9_elob_eloc", "active_crl5_asb9",
        "crl5_asb9_ckb", "tagged_ckb", "proteasome_ckb", "ckb_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    ElonginExchange(pair=pair, partner=adaptor, complexed=module).named("asb9_elongins"),
    ElonginExchange(pair=module, partner=core, complexed=ligase).named("asb9_cul5"),
    AsbCapture(active=ligase, kinase=ckb, bound=occupied, package=donor, tagged=tagged),
    BoundBuffer(bound=occupied, cr=creatine, pcr=phosphocreatine, atp=atp_c, adp=adp_c),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_ckb"),
    Process(bound=busy, free=free, products=products).named("process_ckb"),
    *(Access(pool=s).named("asb9_" + label + "_access") for s, label in (
        (adaptor, "free"), (module, "bc"), (ligase, "assembled"), (ckb, "client"),
    )),
    synthesis(adaptor, 0 * U / T, source="Optional ASB9 cohort."),
    degradation(adaptor, 0.1 / T, source="Borrow 10 T free SOCS2 lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (adaptor, module, ligase, occupied, tagged, busy, products)}

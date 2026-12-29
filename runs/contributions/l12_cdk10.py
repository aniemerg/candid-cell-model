"""Q15131 RHEA:17989. Nuclear ETS2 turnover branch.

PMID 24218572 identifies cyclin M as the activating partner and ETS2
as a CDK10 substrate. PMC4914304 Fig 3 supports contributions of two
serines to COP1/DET1-dependent degradation. Follow the doubly modified
fraction only. Assume nuclear colocalization and competent CRL4A with
one effective COP1:DET1 receptor unit. Compare AMBRA1 recruitment and
cyclin D1 processing at equal ETS2 input and varying cyclin M.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l09_crbn as crl4, l09_spop as n, l09_turnover as p
from runs.contributions.l09_erad import Delivery
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EtsLicensing(Component):
    source = (
        "Assume stable 1:1 CDK10:CCNQ assembly at 1/T per unit partner "
        "and two sequential transfers pooled at 0.5/T at unit kinase "
        "and ATP. Buffer protons and exchange ATP/ADP rapidly with "
        "cytosol. Retain phosphates on the tracked peptide equivalents."
    )
    kinase: Stock = reads_amount(U)
    cyclin: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    ets: Stock = reads_amount(U)
    licensed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    pair = cycle(rate=association * kinase * cyclin,
                 per_cycle=[spend(1, kinase), spend(1, cyclin), form(1, active)])
    modify = cycle(rate=transfer * active * ets * atp,
                   per_cycle=[move(1, ets, licensed), move(2, atp, adp)], publish_extent=True)


kinase, cyclin, active, ets, licensed, receptor, ligase, tagged, busy, fragments = (
    cell.stock(nucleus, name, U) for name in (
        "available_cdk10", "available_ccnq", "cdk10_cyclin_m", "ets2", "bisphospho_ets2",
        "cop1_det1_sets", "crl4a_cop1_det1", "tagged_ets2", "proteasome_ets2", "ets2_peptide_equivalents",
    )
)
route = EtsLicensing(kinase=kinase, cyclin=cyclin, active=active, ets=ets,
                     licensed=licensed, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Finite nuclear kinase and cyclin pulse."),
    degradation(active, 0.1 / T, source="Assume assembled cohort lasts 10 T."),
    crl4.Assembly(scaffold=crl4.cul4a, adaptor=crl4.ddb1, receptor=receptor,
                  active=ligase).named("assemble_crl4a_cop1"),
    degradation(ligase, 0.1 / T, source="Borrow CRL4A-AMBRA1 lifetime."),
    n.Tagging(ligase=ligase, donor=n.nuclear_donor, client=licensed, tagged=tagged).named("tag_ets2"),
    Delivery(extracted=tagged, available=n.nuclear_slots, occupied=busy).named("deliver_ets2"),
    p.Process(bound=busy, free=n.nuclear_slots, products=fragments).named("process_ets2"),
)
# Count one ETS2 each through fragments. Shared proteasome sites recycle.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (kinase, cyclin, active, ets, licensed, receptor, ligase, tagged, busy, fragments)
}

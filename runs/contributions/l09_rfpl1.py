"""O75677, PMID 20725088. Human HeLa expression studies support
proteasome-dependent loss of both cyclin B1 and CDK1, PKC activation
and CDK1 inhibition of RFPL1. Model this only for a supplied G2
cohort of PKC-licensed RFPL1. Select free subunits for effective
presentation. Neither direct ubiquitin transfer nor client order is
resolved. Follow IRP2 phosphorylation and APC competition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l06_ireb2 import cdk, pair, cyclin, atp_c, adp_c
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_fzr1 import tagged
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RfplFeedback(Component):
    source = (
        "One inhibitory phosphorylation per licensed molecule. Borrow "
        "IRP2 unit-input 1 T scale and omit reset during the pulse."
    )
    kinase: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * active * atp,
                 per_cycle=[move(1, active, inhibited), move(1, atp, adp)])


class RfplCommitment(Tagging):
    source = (
        "Assume one precharged package per client, sufficient for "
        "the four-Ub cyclin convention. Lump unresolved ligase partners "
        "into 1 T commitment at unit RFPL1 and donor."
    )


active, inhibited, marked, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "pkc_licensed_rfpl1", "cdk1_inhibited_rfpl1", "rfpl1_tagged_cdk1",
        "proteasome_cdk1", "cdk1_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    RfplFeedback(kinase=pair, active=active, inhibited=inhibited, atp=atp_c, adp=adp_c),
    RfplCommitment(ligase=active, client=cyclin, donor=donor, tagged=tagged).named("rfpl1_ccnb1"),
    RfplCommitment(ligase=active, client=cdk, donor=donor, tagged=marked).named("rfpl1_cdk1"),
    Access(pool=active).named("rfpl1_access"),
    synthesis(active, 0 * U / T, source="Optional licensed RFPL1 cohort."),
    *(degradation(s, 0.1 / T, source="Borrow 10 T mitotic regulator lifetime.")
      for s in (active, inhibited)),
    Delivery(extracted=marked, available=free, occupied=busy).named("deliver_cdk1"),
    Process(bound=busy, free=free, products=products).named("process_cdk1"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, inhibited, marked, busy, products)}

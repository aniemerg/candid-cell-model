"""Q9BVT8. PMID 21343306, HEK293 co-IP and endogenous reductase
turnover support TMUB1 bridging SPFH2/ERLIN2 to gp78. Select a free
ER TMUB1 pulse outside preassembled RNF185. Assume one ERLIN1/2
unit presents one competent SPFH2 contact. Compare ITPR1 sorting,
INSIG1 availability and mevalonate production as AMPK and this
route compete for active reductase. Basal loss stays in l10_hmgcs1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erlin2 import erlin
from runs.contributions.l09_faf2 import gp78, donor, motor, atp_c, adp_c
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_membralin import ExtractionQueue
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_hmgcs1 import hmgcr
from runs.contributions.l11_insig1 import cholesterol, insig1
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Bridge(InhibitorBinding):
    source = "Assume sequential 1/(U T) assembly with 2 T residence per ER contact."


class ReductaseSelection(Component):
    source = (
        "Borrow INSIG1 capture and release from SCAP, simplifying "
        "sterol dependence to a 1 U midpoint proxy. Assume bound "
        "reductase inaccessible for synthesis. Recycle INSIG1 on "
        "transfer of one package at ERLIN2's 1/(U² T) scale."
    )
    site: Stock = reads_amount(U)
    sterol: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    binding = parameter(1.8 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * enzyme * site * sterol / (1 * U + sterol),
                 per_cycle=[move(1, enzyme, bound), spend(1, site)])
    leave = cycle(rate=release * bound, per_cycle=[move(1, bound, enzyme), form(1, site)])
    tag = cycle(rate=activity * ligase * bound * package,
                per_cycle=[move(1, bound, tagged), form(1, site), spend(1, package)], publish_extent=True)


tmub1, pair, ligase, bound, tagged, engaged, released, busy, products = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "available_er_tmub1", "erlin_tmub1", "erlin_tmub1_gp78", "insig1_hmgcr",
        "tagged_hmgcr", "vcp_hmgcr", "extracted_hmgcr", "proteasome_hmgcr", "hmgcr_peptides",
    )
)
parts: tuple[Component, ...] = (
    Bridge(inhibitor=tmub1, partner=erlin, bound=pair).named("tmub1_erlin"),
    Bridge(inhibitor=pair, partner=gp78, bound=ligase).named("tmub1_gp78"),
    ReductaseSelection(site=insig1, sterol=cholesterol, enzyme=hmgcr, bound=bound,
                       ligase=ligase, package=donor, tagged=tagged),
    *(Access(pool=s).named("tmub1_" + key + "_access") for s, key in (
        (gp78, "gp78"), (erlin, "erlin"), (pair, "pair"), (bound, "client"),
    )),
    ExtractionQueue(available=motor, tagged=tagged, engaged=engaged, extracted=released,
                    atp=atp_c, adp=adp_c).named("extract_hmgcr"),
    Delivery(extracted=released, available=free, occupied=busy).named("deliver_hmgcr"),
    Process(bound=busy, free=free, products=products).named("process_hmgcr"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

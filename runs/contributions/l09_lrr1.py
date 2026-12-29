"""Q96L50. PMC3053091 reports cytoplasmic p21 targeting in
human cells. Restrict the comparison to a cytosolic p21 cohort
supplied in place of an equal nuclear input. Keep p27 distinct.
Compare nuclear PSME3 access and cytosolic Elongin competition.
Free p21 may enter the nucleus before capture. Include cytosolic
peptide equivalents separately from nuclear products.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l04_elob import ElonginExchange, pair
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import Recognition, donor
from runs.contributions.l09_psme3 import client
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class P21Entry(Component):
    source = "Assume permissive p21 nuclear localization and net 1 T transit before capture."
    cyt: Stock = reads_amount(U)
    nuc: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=cyt, target=nuc, rate=transit * cyt, publish_total=True)


class LrrCapture(Recognition):
    source = (
        "Borrow FEM1C one Elongin BC per receptor-core set, 1 T "
        "capture at unit ligand and 2 T escape. One charged package "
        "commits one cytosolic p21 with immediate ligase reuse."
    )


precursor, active, cyt, held, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "lrr1_nedd8_cul2_rbx1_sets", "active_crl2_lrr1", "import_ready_p21",
        "crl2_lrr1_p21", "lrr1_tagged_p21", "proteasome_lrr1_p21", "lrr1_p21_peptides",
    )
)
parts: tuple[Component, ...] = (
    P21Entry(cyt=cyt, nuc=client),
    ElonginExchange(pair=pair, partner=precursor, complexed=active).named("assemble_lrr1"),
    LrrCapture(free=active, client=cyt, complexed=held, donor=donor, tagged=tagged),
    *(Access(pool=s).named("lrr1_" + label + "_access") for s, label in (
        (precursor, "precursor"), (active, "active"), (cyt, "p21"), (held, "held"),
    )),
    synthesis(precursor, 0 * U / T, source="Optional preactivated CRL2-LRR1 input."),
    degradation(precursor, 0.1 / T, source="Borrow 10 T FEM1C precursor lifetime."),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_lrr1_p21"),
    Process(bound=busy, free=free, products=products).named("process_lrr1_p21"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (precursor, active, cyt, held, tagged, busy, products)
}

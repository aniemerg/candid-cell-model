"""O15169. PMID 16601693 Fig 4 supports cytosolic accumulation
of Arkadia under TGF-beta and a multimeric Axin-SMAD7-Arkadia
complex. Use the existing mobile Axin equivalents as an AXIN1
proxy, assuming any AXIN2 admixture is interchangeable. Recruitment
withholds scaffold from beta-catenin capture by l12_apc_axin.
Compare phosphodegron production and SMAD2 response at matched
Axin while varying the SMAD7 pulse. Count held in Axin and SMAD7,
and tagged, busy and retired in the SMAD7 total.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_cdk14 import axin
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_rnf111 import active
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding, smad7, blocked
from runs.contributions.l10_tgfbr1 import active as receptor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArkadiaShuttle(Component):
    source = (
        "Use free plus inhibited active TGFBR1 as a TGF-beta proxy "
        "with half-response 1 U. Assume 1 T minimum transit and "
        "1 T cytosolic residence, lumping transport costs. Only "
        "nuclear RNF111 turns over. Assume rapid ternary docking "
        "and generic 1/(U² T) transfer of one charged tag package."
    )
    nuclear: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    _drive = signal + blocked
    export = flow(source=nuclear, target=cyt, rate=transit * nuclear * _drive / (_drive + 1 * U))
    restore = flow(source=cyt, target=nuclear, rate=transit * cyt)
    tag = cycle(rate=transfer * cyt * held * package,
                per_cycle=[move(1, held, tagged), form(1, scaffold), spend(1, package)])


cyt = cell.stock(cytosol, "cytosolic_arkadia", U)
held = cell.stock(cytosol, "axin_smad7", U)
tagged = cell.stock(cytosol, "tagged_smad7", U)
busy = cell.stock(cytosol, "proteasome_smad7", U)
retired = cell.stock(cytosol, "smad7_peptide_equivalents", U)
parts: tuple[Component, ...] = (
    Access(pool=active).named("nuclear_arkadia_access"),
    Access(pool=held).named("axin_smad7_access"),
    InhibitorBinding(inhibitor=smad7, partner=axin, bound=held).named("capture_axin_smad7"),
    ArkadiaShuttle(nuclear=active, cyt=cyt, signal=receptor, blocked=blocked,
                   scaffold=axin, held=held, package=donor, tagged=tagged),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_smad7"),
    Process(bound=busy, free=free, products=retired).named("process_smad7"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cyt, held, tagged, busy, retired)}

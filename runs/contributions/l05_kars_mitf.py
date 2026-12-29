"""R-HSA-9825782 and 9825790. PMID 19524539 and 14975237
support a MAPK-dependent switch from charging toward Ap4A production
in mast cells. Transfer this mechanism to the MITF-M cohort only
as an optional hypothesis. Treat cytosolic KARS1 as active chain
equivalents, one Ser207 phosphate per chain, and resolve dimer release
and import. Assume rapid nucleocytosolic metabolite exchange.

Compare lysyl-tRNA formation and MITF-M availability at equal ERK
across switch rates. Count two KARS1 chains per nuclear dimer.
One MITF dimer and one HINT1 pair remain occupied through docking.
Two ATP supply one Ap4A and PPi. Keep Ap4A on released HINT1 as a
one-ligand equivalent, without resolving higher order assemblies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l05_hint1_ac as hint, l05_kars1 as lys
from runs.contributions.l06_rsk_riok2 import erk
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class KarsSwitch(Component):
    source = (
        "Optional switch 0.1/T at unit kinase and ATP. Assume 1 T "
        "docking, escape and net Ap4A synthesis at unit inputs. "
        "PMC3766370 supports lysyl-AMP and a second ATP. No claim "
        "that free phosphorylated enzyme cannot also produce Ap4A."
    )
    enzyme: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    associated: Stock = reads_amount(U)
    phosphorylated: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    lysine: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    switching = parameter(0.1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    turnover = parameter(2 / (U * U * T), nonnegative=True)
    # R-HSA-9825759. One AIMP2 dimer-binding position on an assembled
    # MSC. Other aaRS locations stay implicit and their catalytic pools
    # are unaffected. Treat the two active chain equivalents as paired.
    # At matched KARS1 vary scaffold seats and follow tRNA charging.
    recruit = cycle(rate=binding * scaffold * enzyme / 2,
                    per_cycle=[move(1, scaffold, associated), spend(2, enzyme)])
    mark = cycle(rate=switching * associated * kinase * atp,
                 per_cycle=[move(2, atp, adp), move(1, associated, phosphorylated)], publish_extent=True)
    depart = cycle(rate=off * phosphorylated,
                   per_cycle=[move(1, phosphorylated, mobile), form(1, scaffold)])
    # R-HSA-9825783 PMID 23159739. No specific import receptor assigned.
    # Borrow RPL5 1 T transit. Count two chains in each cytosolic and
    # nuclear dimer. Vary transit at fixed phosphorylation and follow
    # nuclear docking versus released cytosolic dimers.
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=mobile, target=dimer, rate=transit * mobile, publish_total=True)
    dock = cycle(rate=binding * dimer * pair,
                 per_cycle=[move(1, pair, docked), spend(1, dimer)], publish_extent=True)
    release = cycle(rate=off * docked, per_cycle=[move(1, docked, pair), form(1, dimer)])
    # One effective center per dimer. Each half reaction at 2/T with
    # 1 U partners. Include the intermediate in HINT1, MITF, KARS1,
    # lysine and adenylate totals. Release lysine on second ATP use.
    second = parameter(2 / (U * T), nonnegative=True)
    adenylate = cycle(rate=turnover * docked * atp * lysine,
                      per_cycle=[move(1, docked, intermediate), spend(1, atp), spend(1, lysine), form(1, ppi)],
                      publish_extent=True)
    synthesize = cycle(rate=second * intermediate * atp,
                       per_cycle=[move(1, intermediate, docked), spend(1, atp), form(1, lysine), form(1, signal)],
                       publish_extent=True)
    separate = cycle(rate=binding * docked * signal,
                     per_cycle=[move(1, docked, released), spend(1, signal), form(1, product), form(1, dimer)],
                     publish_extent=True)


dimer, docked, signal, product = (cell.stock(nucleus, name, U) for name in (
    "kars1_p207_dimer", "kars1_p207_mitf_hint1", "ap4a", "ap4a_hint1",
))
scaffold, associated, phosphorylated = (cell.stock(cytosol, name, U) for name in (
    "aimp2_msc_kars1_seats", "msc_kars1_dimer", "msc_kars1_p207_dimer",
))
mobile = cell.stock(cytosol, "released_kars1_p207_dimer", U)
intermediate = cell.stock(nucleus, "mitf_hint1_kars1_lys_amp", U)
route = KarsSwitch(scaffold=scaffold, associated=associated, phosphorylated=phosphorylated,
                   mobile=mobile, intermediate=intermediate, enzyme=lys.active, kinase=erk, atp=lys.atp_c, adp=adp_c, dimer=dimer,
                   pair=hint.plain, docked=docked, lysine=lys.lys_c, ppi=lys.ppi, signal=signal,
                   product=product, released=hint.mitf.free)
parts: tuple[Component, ...] = (
    # Two active chains per MSC dimer until the switch. Match the
    # existing per-chain coefficient and protect associated protein.
    *(lys.CytosolicCharging(enzyme=associated, lys=lys.lys_c, free=carrier, charged=charged,
                           atp=lys.atp_c, amp_out=lys.amp, ppi_out=lys.ppi,
                           activity=0.2 / (U * U * U * T)).named(label)
      for carrier, charged, label in ((lys.t6a, lys.early, "msc_kars_t6a"),
                                      (lys.modified, lys.late, "msc_kars_ms2t6a"))),
    route, Access(pool=lys.active).named("kars1_switch_access"),
    Access(pool=hint.plain).named("mitf_hint1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (scaffold, associated, phosphorylated, mobile, dimer, docked, signal, product, intermediate)}

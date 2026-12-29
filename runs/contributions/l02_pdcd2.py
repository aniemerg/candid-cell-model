"""Q16342, PMID 33245768. Human PDCD2 captures nascent uS5.
Uncaptured completions enter the soluble PRMT3 cohort. Escort to
nuclear assembly is one supported route. Select precursors missing
uS5, eS7 and eS27 and insert uS5 first for bookkeeping. Compare
soluble methylation and subsequent eS7 recruitment across PDCD2
pulses. Count captured ribosomes until termination and one PDCD2
from capture through nuclear return. One uS5 remains per particle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l06_rps7 import precursor
from runs.contributions.l09_prmt3 import substrate
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis
from runs.contributions.l03_pink1_ub import parkin
from runs.contributions.l09_rnf144a import EndosomalRbr
from runs.contributions.l09_turnover import Process, free as proteasome
from runs.contributions.l09_ube2l3 import charged, idle
from runs.contributions.l09_uba6 import ubiquitin


class Us5Escort(Component):
    source = (
        "Assume capture at 1/(U T), matched completion scale and "
        "1 T each direction with transport machinery buffered. Borrow "
        "eS7 assembly 4/(U T) and release at incorporation."
    )
    translating: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    caught: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    incorporation = parameter(4 / (U * T), nonnegative=True)
    capture = cycle(rate=association * translating * free,
                    per_cycle=[move(1, translating, caught), spend(1, free)])
    finish = cycle(rate=completion * caught,
                   per_cycle=[move(1, caught, complexed), form(1, ribosome)])
    enter = flow(source=complexed, target=imported, rate=transit * complexed)
    assemble = cycle(rate=incorporation * imported * vacant,
                     per_cycle=[move(1, vacant, assembled), move(1, imported, released)],
                     publish_extent=True)
    recycle = flow(source=released, target=free, rate=transit * released)


message, busy, free, caught, paired = cyt = tuple(cell.stock(cytosol, name, U) for name in (
    "rps2_template", "rps2_translating", "pdcd2", "pdcd2_rps2_80s", "pdcd2_rps2",
))
imported, vacant, released = nuc = tuple(cell.stock(nucleus, name, U) for name in (
    "pdcd2_rps2", "pre40s_lacking_rps2_rps7_rps27", "pdcd2_released",
))
class EscortTag(EndosomalRbr):
    source = (
        "PMID 19146857 reports Parkin interaction and ubiquitination "
        "of PDCD2 isoform 1. Select the free cytosolic cohort. Assume "
        "soluble competent Parkin with UBE2L3, borrowing TUBB relay "
        "kinetics. Four distributive transfers are an illustrative "
        "disposal threshold, without a linkage assignment."
    )


class EscortCommitment(Component):
    source = (
        "Assume proteasomal commitment of tagged escort with immediate "
        "deubiquitination at 1/(U T), followed by shared processing. "
        "Replace prior implicit free loss. Tagged forms cannot capture uS5."
    )
    tagged: Stock = reads_amount(U)
    slots: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    recycled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    dock = cycle(rate=capture * tagged * slots,
                 per_cycle=[move(1, tagged, occupied), spend(1, slots), form(4, recycled)],
                 publish_extent=True)


steps = tuple(tuple(cell.stock(cytosol, f"pdcd2_{i}_{stage}", U)
                    for stage in ("parkin", "charged", "relay", "tagged")) for i in range(1, 5))
occupied = cell.stock(cytosol, "proteasome_pdcd2", U)
products = cell.stock(cytosol, "processed_pdcd2", U)
# Each step i carries i ubiquitins after donor capture and i-1
# before. Return all four on commitment. Count one escort in every
# state through products and one Parkin until each transfer.
translation = tr.Translation(message=message, free=tr.free, engaged=busy, product=substrate).named("rps2_translation")
parts: tuple[Component, ...] = (
    translation, Access(pool=busy).named("rps2_cotranslational_access"),
    Access(pool=free).named("pdcd2_free_access"),
    Us5Escort(translating=busy, free=free, caught=caught, ribosome=tr.free, complexed=paired,
              imported=imported, vacant=vacant, assembled=precursor, released=released),
    synthesis(free, 0 * U / T, source="Optional PDCD2 pulse."),
    *(part for i, (pair, ternary, intermediate, tagged) in enumerate(steps) for part in (
        Access(pool=pair).named(f"pdcd2_pair_access_{i}"),
        EscortTag(enzyme=parkin, client=free if i == 0 else steps[i-1][3], pair=pair,
                  charged=charged, ternary=ternary, intermediate=intermediate,
                  idle=idle, tagged=tagged).named(f"pdcd2_tag_{i}"),
    )),
    EscortCommitment(tagged=steps[-1][3], slots=proteasome, occupied=occupied, recycled=ubiquitin),
    Process(bound=occupied, free=proteasome, products=products).named("process_pdcd2"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in cyt + nuc + (occupied, products) + sum(steps, ())}

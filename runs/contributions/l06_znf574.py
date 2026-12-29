"""Exclude explicit assembly failures from new initiation capacity.

With an equal l06_gtpbp4 precursor pulse, compare the assembly challenge
on and off through l05_processome.supply.reserve. At fixed challenge vary
ZNF574 to distinguish clearance from production. Failed particles never
become initiation competent simply because recognition is slow. Neither
ordinary occupancy nor the separate translation stall route implies damage.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l06_gtpbp4 as late, l09_turnover as proteasome, l10_cyclase
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssemblySurveillance(Component):
    source = (
        "Q6ZN55 rows 498339 and 498341–3 (IDA), PMID 40328246 human "
        "uL16 assembly reporter. Represent defective cytosolic pre-60S "
        "after normal export and GTPBP4 release as a competing exit. "
        "Reuse the GTP debit of late.finish. The challenge is a scenario "
        "input, incidence unknown. ZNF574 binding commits one representative "
        "protein to proteasomal processing. Archive one residual particle "
        "per handoff without assigning rRNA fate. Pool ubiquitination "
        "and disassembly. Assume stable factor over this short pulse."
    )
    precursor: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    defective: Stock = reads_amount(U)
    znf: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(precursor, capacity=ceiling * precursor, grant=proportional)
    challenge = parameter(0 / (U * T), nonnegative=True)
    # Compare 1/(U T) challenge with basal late release. Each clearance
    # step runs at 1/T at 0.5 U partner, near proteasome turnover.
    recognition = parameter(2 / (U * T), nonnegative=True)
    delivery = parameter(2 / (U * T), nonnegative=True)
    fail = cycle(
        rate=challenge * precursor * gtp,
        per_cycle=[spend(1, precursor), spend(1, gtp), form(1, gdp),
                   form(1, factor), form(1, defective)],
        publish_extent=True,
    )
    recruit = cycle(rate=recognition * znf * defective,
                    per_cycle=[spend(1, znf), spend(1, defective), form(1, held)])
    handoff = cycle(
        rate=delivery * held * free,
        per_cycle=[spend(1, held), spend(1, free), form(1, znf), form(1, occupied), form(1, remnant)],
        publish_extent=True,
    )


znf = cell.stock(cytosol, "available_znf574", U)
defective = cell.stock(cytosol, "defective_pre60s", U)
held = cell.stock(cytosol, "znf574_pre60s", U)
occupied = cell.stock(cytosol, "proteasome_rasp_client", U)
remnant = cell.stock(cytosol, "retired_pre60s_remnant", U)
peptides = cell.stock(cytosol, "rasp_client_peptides", U)
route = AssemblySurveillance(
    precursor=late.bound, factor=late.active, gtp=l10_cyclase.gtp, gdp=l10_cyclase.gdp,
    defective=defective, znf=znf, held=held, free=proteasome.free, occupied=occupied, remnant=remnant,
)
clear = proteasome.Process(bound=occupied, free=proteasome.free, products=peptides).named("clear_rasp")
parts: tuple[Component, ...] = (route, clear)
start: dict[Stock, Quantity] = {
    znf: 0.5 * U, defective: 0 * U, held: 0 * U, occupied: 0 * U, remnant: 0 * U, peptides: 0 * U,
}

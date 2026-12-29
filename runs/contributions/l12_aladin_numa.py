"""PMID 26246606 reports ALADIN-dependent spindle localization
in HeLa cells. PMID 26832443 supports Aurora A-dependent NuMA
exchange and cortical distribution. Distinguish retention of inactive
kinase from active kinase action on already localized NuMA. Assume
local transfer to TPX2 on ALADIN release, without direct AAAS:NuMA
binding or a claim about net pole abundance.

Compare cortical dynein recruitment across ALADIN availability at
matched TPX2. One kinase passes to the existing active pool. One
effective phosphate per released NuMA dimer persists in all three
new states during this short metaphase interval.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_numa_end import bound, end, polymer
from runs.contributions.l01_tacc3 import partner, active, atp_c, adp_c
from runs.contributions.l08_aaas import localized, aladin
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_numa1 import CorticalMotor, cortex, dynein, dynactin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PoleExchange(Component):
    source = (
        "Borrow TPX2 1/(U T) association and TACC3 1/(U² T) "
        "transfer. Assume accessible minus-end contacts lacking "
        "dynein can release modified NuMA with their lattice intact."
    )
    local: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    tpx2: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    handoff = cycle(rate=capture * local * tpx2,
                    per_cycle=[move(1, local, kinase), spend(1, tpx2), form(1, anchor)])
    release = cycle(rate=transfer * kinase * attached * atp,
                    per_cycle=[move(1, attached, marked), move(1, atp, adp), form(1, site), form(1, lattice)],
                    publish_extent=True)


marked, docked, engaged = states = tuple(cell.stock(cytosol, "aurka_numa_" + key, U)
                                        for key in ("mobile", "cortical", "cortical_motor"))
parts: tuple[Component, ...] = (
    Access(pool=localized).named("pole_aladin_aurka_access"),
    PoleExchange(local=localized, anchor=aladin, tpx2=partner, kinase=active, attached=bound,
                 site=end, lattice=polymer, marked=marked, atp=atp_c, adp=adp_c),
    CorticalMotor(numa=marked, cortex=cortex, anchored=docked, motor=dynein,
                  adaptor=dynactin, recruited=engaged).named("aurka_cortical_numa"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

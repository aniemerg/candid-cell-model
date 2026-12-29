"""TRAF2 partitions mTOR-bound MLST8 away from AKT1 priming.

Q12933, PMID 28489822 (HEK293 cells) supports K63 ubiquitination
of MLST8 and reduced binding to mTORC2 partners. Treat the SIN1/RICTOR
side as one exchangeable unit per catalytic protomer, without resolving
dimerization or routing released mTOR into mTORC1. The existing mTORC2
source and loss govern both totals. Compare active + core + marked with
active + partners. Released chain equivalents preserve package counts.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l05_ins_eif4b import mtorc2
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MLST8Switch(Component):
    source = (
        "PMID 28489822. Assume exchange twice as fast as the 0.1/T "
        "mTORC2 loss. Unit encounter scales for reassembly and for "
        "tagging versus OTUD7B removal. One precharged package counts "
        "all K63 marks for a core. Assume full exclusion until cleared."
    )
    active: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    package: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    dub: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    exchange = parameter(0.2 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    writing = parameter(1 / (U * U * T), nonnegative=True)
    clearance = parameter(1 / (U * T), nonnegative=True)
    separate = cycle(rate=exchange * active,
                     per_cycle=[spend(1, active), form(1, core), form(1, partners)])
    assemble = cycle(rate=binding * core * partners,
                     per_cycle=[spend(1, core), spend(1, partners), form(1, active)],
                     publish_extent=True)
    tag = cycle(rate=writing * ligase * core * package,
                per_cycle=[spend(1, core), spend(1, package), form(1, marked)],
                publish_extent=True)
    remove = cycle(rate=clearance * dub * marked,
                   per_cycle=[spend(1, marked), form(1, core), form(1, released)])


core = cell.stock(cytosol, "mtorc2_exchangeable_mtor_mlst8", U)
partners = cell.stock(cytosol, "mtorc2_exchangeable_sin1_rictor", U)
marked = cell.stock(cytosol, "mtor_mlst8_k63", U)
released = cell.stock(cytosol, "released_mlst8_chain_packages", U)
traf2 = cell.stock(cytosol, "active_traf2", U)
otud7b = cell.stock(cytosol, "active_otud7b", U)
switch = MLST8Switch(active=mtorc2, core=core, partners=partners, ligase=traf2,
                     package=donor, marked=marked, dub=otud7b, released=released)
parts: tuple[Component, ...] = (
    switch, Access(pool=mtorc2).named("mtorc2_exchange_access"),
    Access(pool=core).named("mlst8_access"),
    *(synthesis(s, 0.05 * U / T, source="Assume 0.5 U steady active pool.")
      for s in (traf2, otud7b)),
    *(degradation(s, 0.1 / T, source="Borrow mTORC2 10 T lifetime.")
      for s in (traf2, otud7b)),
)
start: dict[Stock, Quantity] = {
    core: 0 * U, partners: 0 * U, marked: 0 * U, released: 0 * U,
    traf2: 0.5 * U, otud7b: 0.5 * U,
}

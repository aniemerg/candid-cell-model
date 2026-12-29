"""R-HSA-450580. PMID 10559216 motivates a second AUF1 dimer.
PMID 12136087 supports p37 susceptibility. Extend the FOS cohort
as a conditional p37-like pulse. Do not infer p37 E3 identity
from p40 assays in PMC3648078. Track one FOS and four AUF1
through commitment. Compare free eIF4G and competing donor use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_auf1_fos import bound as dimer
from runs.contributions.l05_auf1 import complexed, free, scaffold, hspa8
from runs.contributions.l12_mk5 import site
from runs.contributions.l09_fem1a import donor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AufCommitment(Component):
    source = (
        "Add one free AUF1 and one AUF1:eIF4G:HSC70 to the FOS "
        "dimer with one HSPB1 site, other factors buffered. Assume "
        "unit-input recruitment in 1 T, 2 T residence. Release "
        "protein partners on the fourth transfer, retaining FOS."
    )
    pair: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    fourth: Stock = reads_amount(U)
    hsp: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    triple: Stock = reads_amount(U)
    supply: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    eif: Stock = reads_amount(U)
    hsc: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=recruitment * pair * third * fourth * hsp,
                     per_cycle=[move(1, pair, assembled), spend(1, third), spend(1, fourth), spend(1, hsp)])
    detach = cycle(rate=escape * assembled,
                   per_cycle=[move(1, assembled, pair), form(1, third), form(1, fourth), form(1, hsp)])
    finish = cycle(rate=transfer * triple * supply,
                   per_cycle=[move(1, triple, tagged), spend(1, supply),
                              form(1, eif), form(1, hsc), form(1, hsp)], publish_extent=True)


class AufTransfer(Component):
    source = (
        "For this black-box event interpret each precharged package "
        "as one Ub. Assume excess unidentified ligase, 1 T transfer "
        "at unit donor as for FEM1A. Linkage and distribution unknown."
    )
    prior: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    following: Stock = reads_amount(U)
    rate_constant = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=rate_constant * prior * donor,
                per_cycle=[move(1, prior, following), spend(1, donor)])


states = tuple(cell.stock(cytosol, f"fos_auf1_tetramer_{n}ub", U) for n in range(5))
tagged = states[4]
parts: tuple[Component, ...] = (
    AufCommitment(pair=dimer, third=free, fourth=complexed, hsp=site, assembled=states[0],
                  triple=states[3], supply=donor, tagged=tagged, eif=scaffold, hsc=hspa8),
    *(AufTransfer(prior=states[i], donor=donor, following=states[i+1]).named(f"auf1_tag_{i+1}")
      for i in range(3)),
    Access(pool=dimer).named("auf1_fos_dimer_access"),
    Access(pool=complexed).named("auf1_chaperone_access"),
    Access(pool=states[0]).named("auf1_fos_assembled_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

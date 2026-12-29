"""Q5SQI0 RHEA:15277, PMID 21068373 and 23071314. Reported
Km values of 2.2 micromolar acetyl-CoA and 2 micromolar free alpha
tubulin do not calibrate effective dimer binding or lattice transfer.
Borrow donor saturation, leaving units illustrative. Follow soluble
alpha-GTP beta-GDP dimers only. Retain both nucleotides throughout.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_atat1 import active
from runs.contributions.l01_hdac6 import dimer
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l01_tbcd import resting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SolubleAcetylation(Component):
    source = (
        "Assume unit-input capture competes equally with TBCD exchange. "
        "Assume 1/T escape and 0.2/T maximum transfer, favoring lattice "
        "over soluble modification. Use a 1 U donor half-scale. Share free "
        "enzyme and substrate at 2/T. Bound enzyme escapes retirement "
        "and cannot mark KRIT1 sites until released. Protons buffered."
    )
    enzyme: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    enzymes = share(enzyme, capacity=limit * enzyme, grant=proportional)
    substrates = share(free, capacity=limit * free, grant=proportional)
    complexes = share(bound, capacity=limit * bound, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.2 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    capture = cycle(rate=binding * enzyme * free,
                    per_cycle=[move(1, enzyme, bound), spend(1, free)])
    escape = cycle(rate=off * bound, per_cycle=[move(1, bound, enzyme), form(1, free)])
    mark = cycle(rate=transfer * bound * acetyl / (half + acetyl),
                 per_cycle=[move(1, bound, enzyme), form(1, marked), move(1, acetyl, coa)],
                 publish_extent=True)


bound = cell.stock(cytosol, "atat1_resting_tubulin", U)
reaction = SolubleAcetylation(enzyme=active, free=resting, bound=bound,
                              marked=dimer, acetyl=donor, coa=coa)
parts: tuple[Component, ...] = (reaction,)
# Count bound in ATAT1 and tubulin totals. HDAC6 releases acetate and resting.
start: dict[Stock, Quantity] = {bound: 0 * U}

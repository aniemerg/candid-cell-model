"""Q86TU7 RHEA:19369. PMID 30526847 and 30785395 report SAM Km
0.116 and 0.111 micromolar respectively, not ACTB half-scales.
Use donor saturation without converting concentration to U. Supply
a finite cytosolic cohort with accessible unmethylated His73, separate
from already mixed ACTB. Never charge SAM again on filament return.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount, share
from runs.contributions.destinations import filament
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class ActinMethylation(Component):
    source = (
        "Treat shared nuclear donor and product as rapidly exchanging "
        "with cytosol. Assume 1 U half-scales, 2/T saturated turnover "
        "and a competing 0.5/T escape to bulk monomer. Buffer protons. "
        "For a tracer committed to assembly borrow destinations 0.6/T "
        "incorporation, without a methylation-dependent rate multiplier. "
        "Limit total precursor use to 3/T."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    methylated: Stock = reads_amount(U)
    bulk: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    limit = parameter(3 / T, nonnegative=True)
    access = share(precursor, capacity=limit * precursor, grant=proportional)
    turnover = parameter(2 / T, nonnegative=True)
    actin_half = parameter(1 * U, within=(0.001, 1000))
    sam_half = parameter(1 * U, within=(0.001, 1000))
    escape = parameter(0.5 / T, nonnegative=True)
    addition = parameter(0.6 / T, nonnegative=True)
    modify = cycle(rate=turnover * enzyme * precursor / (actin_half + precursor)
                   * donor / (sam_half + donor),
                   per_cycle=[move(1, precursor, methylated), move(1, donor, product)],
                   publish_extent=True)
    bypass = flow(source=precursor, target=bulk, rate=escape * precursor)
    insert = flow(source=methylated, target=polymer, rate=addition * methylated, publish_total=True)


enzyme = cell.stock(cytosol, "active_setd3", U)
precursor = cell.stock(cytosol, "actb_h73_accessible", U)
marked = cell.stock(cytosol, "actb_h73_methylated_before_insertion", U)
reaction = ActinMethylation(enzyme=enzyme, precursor=precursor, methylated=marked,
                            bulk=actb_protein, polymer=filament, donor=sam, product=sah)
# SETD3 (UniProt Q86TU7, RHEA:19369) supplies the cytosol pool read by ActinMethylation.
# Delay cytosolic competence by one effective folding step. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "SETD3", enzyme, 0.05 * U / T,
    source='Assume effective supply balances 1 U.',
    route="folding", existing_message=True,
)
parts: tuple[Component, ...] = (
    reaction,
    *expression_birth.parts,
    degradation(enzyme, 0.05 / T, source="Assume 20 T mean active lifetime."),
)
# Substitute precursor for an equal ACTB pulse. Each modification yields
# one SAH and counts once in marked plus cumulative first insertions.
start: dict[Stock, Quantity] = {enzyme: 1 * U, precursor: 0 * U, marked: 0 * U}
start.update(expression_birth.start)

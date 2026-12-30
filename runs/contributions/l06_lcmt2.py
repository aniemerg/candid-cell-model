"""Vary LCMT2 at equal TYW5 input and follow donor competition with TYW3.
Each completion consumes one CO2, with two SAM for OHyW* and one for yW-58.
Completion denotes side-chain chemistry only, without assuming charging.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions.l03_bbox1 import gas
from runs.contributions.l05_tyw5 import intermediate
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l12_tyw2 import late
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WybutosineCompletion(Component):
    source = (
        "Reactome 99 R-HSA-6783473, PMID 20739293: hydroxylated TYW5 "
        "product precedes LCMT2. Borrow dual methyl transfers and CO2 "
        "fixation from yeast TYW4 (PMC2685095). Model a single committed "
        "event including ester formation, without assigning order. Use "
        "rapid nucleocytosolic SAM exchange as in l12_tyw2. Assume 1/T "
        "turnover at 1 U acceptor, 4 U SAM and 1 U CO2. Effective linear "
        "donor dependence represents a limiting transfer, not cooperativity. "
        "Reactome 99 R-HSA-6782890 inferred from yeast: yW-58 already "
        "carries the ester and needs only methoxycarbonylation. R-HSA-6782881 "
        "assigns the prior methylation of yW-72 to LCMT2 by yeast analogy. "
        "Resolve this competing branch using the TYW3 output before TYW5, "
        "with the TYW3 unit methyl transfer scale and two unit exits per T. "
        "Assume equal competitive "
        "binding at 1 U per substrate, retaining original unit-input rate."
    )
    enzyme: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ester: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    wybutosine: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    carbon: Stock = reads_amount(U)
    activity = parameter(0.25 / (U * U * U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    branch = share(precursor, capacity=ceiling * precursor, grant=proportional)
    methylation = parameter(0.25 / (U * U * T), nonnegative=True)
    _available = enzyme * (2 * U) / (1 * U + precursor + acceptor + ester)
    esterify = cycle(rate=methylation * _available * precursor * donor,
                     per_cycle=[move(1, precursor, ester), move(1, donor, spent)],
                     publish_extent=True)
    finish_ester = cycle(rate=activity * _available * ester * donor * carbon,
                         per_cycle=[move(1, ester, wybutosine), move(1, donor, spent),
                                    spend(1, carbon)], publish_extent=True)
    complete = cycle(rate=activity * _available * acceptor * donor * carbon,
                     per_cycle=[move(1, acceptor, modified), move(2, donor, spent),
                                spend(1, carbon)], publish_extent=True)


active = cell.stock(cytosol, "active_lcmt2", U)
modified = cell.stock(cytosol, "trna_phe_ohyw", U)
ester = cell.stock(cytosol, "trna_phe_yw58", U)
wybutosine = cell.stock(cytosol, "trna_phe_yw", U)
reaction = WybutosineCompletion(enzyme=active, acceptor=intermediate, modified=modified,
                               donor=sam, spent=sah, carbon=gas,
                               precursor=late, ester=ester, wybutosine=wybutosine)
supply = synthesis(active, 0.1 * U / T, source="Assume unit steady supply matching TYW5.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime from l05_tyw5.")
parts: tuple[Component, ...] = (reaction, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U, modified: 0 * U, ester: 0 * U, wybutosine: 0 * U}


# LCMT2 (UniProt O60294, RHEA:36903) supplies the cytosol pool read by WybutosineCompletion.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "LCMT2", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)

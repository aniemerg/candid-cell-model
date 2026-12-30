"""Q8N6R0 RHEA:51736 twice, PMID 30143613. Select the
lysine-directed domain and Lys55 of cytosolic eEF1A1. Hold
N-terminal methylation fixed. Track a newly available cohort
until it joins the existing accessible eEF1A1 pool. Do not
assign an obligatory mark or universal codon response.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l09_abtb1 import client
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class LysineMaturation(Component):
    source = (
        "Assume nucleotide-free substrate and competition between "
        "bare and singly marked Lys55, one T per saturated transfer "
        "and unit midpoints. Buffer protons. Allow either intermediate "
        "to enter the common client pool after a 2 T mean wait. "
        "Assume immediate handoff after the second transfer."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    _rate = turnover * enzyme * donor / (1 * U + donor) / (1 * U + bare + mono)
    first = cycle(
        rate=_rate * bare,
        per_cycle=[move(1, bare, mono), move(1, donor, released)], publish_extent=True,
    )
    second = cycle(
        rate=_rate * mono,
        per_cycle=[move(1, mono, available), move(1, donor, released)], publish_extent=True,
    )
    skip = flow(source=bare, target=available, rate=escape * bare)
    partial = flow(source=mono, target=available, rate=escape * mono, publish_total=True)


active = cell.stock(cytosol, "active_mettl13", U)
bare = cell.stock(cytosol, "new_eef1a1_k55", U)
mono = cell.stock(cytosol, "new_eef1a1_k55me1", U)
route = LysineMaturation(enzyme=active, bare=bare, mono=mono, available=client,
                         donor=sam, released=sah)
# METTL13 (UniProt Q8N6R0, RHEA:51736) supplies the cytosol pool read by LysineMaturation.
# Assume effective cytosolic competence at chain release. Assume one available site per
# mature chain, with any partners permissive.
# Select this gene in expression_sources.DETAILED for finite mRNA and shared ribosomes.
expression_birth = expression_sources.supply(
    "METTL13", active, 0.05 * U / T,
    source='Balance unit active enzyme supply.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route, Access(pool=bare).named("k55_first_access"), Access(pool=mono).named("k55_second_access"),
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Assume 20 T lifetime over a short maturation pulse."),
)
# Compare SAM remaining for CAMKMT at matched bare input. SAH
# produced = mono + cumulative partial + twice cumulative second.
start: dict[Stock, Quantity] = {active: 1 * U, bare: 0 * U, mono: 0 * U}
start.update(expression_birth.start)

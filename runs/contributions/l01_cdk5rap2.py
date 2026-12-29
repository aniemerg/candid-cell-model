"""Can one CDK5RAP2-recruited gamma ring also engage NME7?

Q96SN8, PMID 21135143 reports NME7 in gamma-TuNA-bound human
gamma-TuRC. Model co-occupancy of the l12_lrrk1 ring without assuming
direct NME7 binding to CDK5RAP2. Compare soluble tubulin demand and
BRSK1-dependent ring capture as active NME7 varies. The new complex
retains one marked scaffold, its phosphate, fourteen gamma equivalents
and one NME7. Moving a ring here removes its original growth activity
until release. Count only alpha/beta dimers toward added polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_nme7 import active, route, capture
from runs.contributions.l12_lrrk1 import bound
from runs.contributions.l06_ift74 import soluble, polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JointNucleation(Component):
    source = (
        "Assume NME7 can join after ring recruitment, then must leave "
        "before scaffold release. Borrow 1 T unit recruitment and 2 T "
        "residence. Transfer l01_nme7 relative gain as sensitivity "
        "case only with no multiplicative extra CDK5RAP2 activation. "
        "Use the existing buffered nucleotide convention."
    )
    ring: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    joint: Stock = reads_amount(U)
    dimers: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = cycle(rate=bind * ring * enzyme,
                 per_cycle=[move(1, ring, joint), spend(1, enzyme)])
    leave = cycle(rate=off * joint, per_cycle=[move(1, joint, ring), form(1, enzyme)])
    grow = flow(source=dimers, target=lattice,
                rate=capture.gain * 14 * joint * route.gain * dimers, publish_total=True)


joint = cell.stock(cytosol, "phospho_cdk5rap2_gamma_ring_nme7", U)
parts: tuple[Component, ...] = (
    Access(pool=bound).named("cdk5rap2_ring_access"),
    JointNucleation(ring=bound, enzyme=active, joint=joint, dimers=soluble, lattice=polymer),
)
start: dict[Stock, Quantity] = {joint: 0 * U}

"""EB3 (MAPRE3, Q9UPY8) loads dynactin at growing ends through
p150Glued (DCTN1, Q14203) without CLIP-170.

PMID 14514668 (Bu and Su 2003, human proteins, binding and cell
expression): EB1 family members, EB3 included, bind p150Glued
through their carboxy-terminal EB1-like motif. The p150Glued site
is residues 18 to 111, and the EB region overlaps the one used for
APC. Microtubule binding needs only the amino-terminal CH domain,
so an EB3 dimer on a growing end can hold dynactin. PMID 19146815
concerns EB3 and p140Cap in spines and is not used. No affinity or
rate is reported.

Consequence. l12_clip1 loads dynactin on EB3 only through a
CLIP-170 pair. Here the EB3 dimer of l12_mapre3 on accessible
polymer takes free dynactin of l11_dynactin directly and hands it
to dynein and BICD2, forming the existing processive complex and
returning EB3. Other routes changed: retrograde BICD2 cargo
delivery gains an entry that does not need CLIP-170, and an EB3
dimer holding dynactin is not free for TTBK2, CLASP2, calcineurin,
MAP1B or the Golgi end complex. Compare delivered cargo and free
EB3 at matched dynactin with and without CLIP-170.

Assumed: direct capture at half the CLIP-170 route's coefficient,
because the neuronal ordering study cited in l12_mapre1 found
CLIP-170 needed for most tip dynactin. The same residence, lattice
dependence and BICD2 handoff as that route. The hepatocyte DCTN1
half-life in the packet (PMID 29449567, 101 to 129 h) is not mapped
to T and no dynactin loss is added. Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_dynactin import active, bicd2, dynactin, dynein
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DirectTipLoading(Component):
    source = (
        "PMID 14514668. Assumed 0.5/(U T) capture, half of the "
        "l12_mapre1 tip route, with its 1 T residence, 1 U lattice "
        "half-response and 0.5/(U2 T) assembly with dynein and BICD2. "
        "One dynactin per EB3 dimer. EB3 returns at release or handoff."
    )
    end: Stock = reads_amount(U)
    lattice: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    assemble = parameter(0.5 / (U * U * T), nonnegative=True)
    load = cycle(rate=capture * end * scaffold * lattice / (1 * U + lattice),
                 per_cycle=[move(1, end, loaded), spend(1, scaffold)], publish_extent=True)
    unload = cycle(rate=release * loaded,
                   per_cycle=[move(1, loaded, end), form(1, scaffold)])
    handoff = cycle(rate=assemble * loaded * motor * adaptor,
                    per_cycle=[move(1, loaded, end), spend(1, motor), spend(1, adaptor),
                               form(1, assembled)], publish_extent=True)


loaded = cell.stock(cytosol, "tip_eb3_dynactin", U)
parts: tuple[Component, ...] = (
    Access(pool=loaded).named("l02b_tip_eb3_dynactin_access"),
    DirectTipLoading(end=eb3, lattice=polymer, scaffold=dynactin, loaded=loaded, motor=dynein,
                     adaptor=bicd2, assembled=active).named("l02b_eb3_dynactin_tip_loading"),
)
# Loaded counts one EB3 dimer and one dynactin. No polymer is used.
start: dict[Stock, Quantity] = {loaded: 0 * U}

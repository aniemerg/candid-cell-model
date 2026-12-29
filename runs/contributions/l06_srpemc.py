"""For an EMC-compatible surface cargo pulse disable lumped handoff in
l06_srp68 and direct completion in l11_lat2. With receptor supplied, vary
tail-anchor competition. Each ternary particle retains SRP, receptor,
two nucleotides and one ribosome. EMC takes only the ribosome and chain.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l02_emc import available as emc
from runs.contributions.l06_srp68 import available, bound, docked
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AnchorTransfer(Component):
    source = (
        "Reactome 99 R-HSA-9986695, PMID 36764302. Consider the retained "
        "signal-anchor class only. Reactome 99 R-HSA-9988084, PMID 34020957: "
        "SRP54-GTP engages SRPRA on the SRPRA:SRPRB heterodimer. Track "
        "one receptor GTP on SRPRA, leaving the SRPRB nucleotide implicit. "
        "Assume reversible loading with 1 U dissociation scale, then "
        "charge both hydrolyses at productive handoff. "
        "Other nucleotide states buffered. Assume 1 T for docking at unit "
        "receptor and GTP and 1 T for handoff at unit free EMC. Insertion "
        "matches l02_emc (1/T). Existing SRP handoff remains an alternative "
        "for mixed cohorts, with a shared illustrative 4/T ceiling."
    )
    captured: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    srp: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    insertase: Stock = reads_amount(U)
    inserting: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(captured, capacity=ceiling * captured, grant=proportional)
    receptor_access = share(receptor, capacity=ceiling * receptor, grant=proportional)
    primed_access = share(primed, capacity=ceiling * primed, grant=proportional)
    loading = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    docking = parameter(1 / (U * T), nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    insertion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=loading * receptor * donor,
                 per_cycle=[move(1, receptor, primed), spend(1, donor)])
    unbind = cycle(rate=release * primed,
                   per_cycle=[move(1, primed, receptor), form(1, donor)])
    load = cycle(rate=docking * captured * primed,
                 per_cycle=[move(1, captured, loaded), spend(1, primed)], publish_extent=True)
    transfer = cycle(rate=handoff * loaded * insertase,
                     per_cycle=[move(1, loaded, inserting), spend(1, insertase), form(1, srp),
                                form(1, receptor), form(2, spent), form(2, pi)], publish_extent=True)
    insert = cycle(rate=insertion * inserting,
                   per_cycle=[move(1, inserting, delivered), form(1, insertase)])


receptor = cell.stock(cytosol, "er_srp_receptor_available", U)
primed = cell.stock(cytosol, "er_srp_receptor_gtp", U)
loaded = cell.stock(cytosol, "srp_receptor_anchor_80s_two_gtp", U)
inserting = cell.stock(cytosol, "emc_surface_anchor_80s", U)
targeting = AnchorTransfer(captured=bound, receptor=receptor, primed=primed, loaded=loaded, srp=available,
                           donor=gtp, spent=gdp, pi=phosphate_c, insertase=emc,
                           inserting=inserting, delivered=docked)
supply = synthesis(receptor, 0 * U / T, source="Optional receptor pulse.")
loss = degradation(receptor, 0.05 / T, source="Assume free receptor lifetime 20 T.")
parts: tuple[Component, ...] = (targeting, supply, loss)
start: dict[Stock, Quantity] = {receptor: 0 * U, primed: 0 * U, loaded: 0 * U, inserting: 0 * U}

"""Reversible ligand retention during an optional surface MET pulse.

O60687 GO:0036458. PMID 22242148 observed dose-dependent HGF binding
to secreted SRPX2. Assume competition for free ligand, excluding direct
handoff or ternary binding. PMID 27489582 links HGF-MET to coated pits.
Use pit-associated DAB2 as a local availability proxy as in l05_cadm4,
without assuming a direct MET-DAB2 interaction. Track only one ATP
transfer per effective ligand-occupied receptor set (human MET, UniProt
P08581 kinase activity), pooling multimerization and other sites.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GrowthFactorPartition(Component):
    source = (
        "Closed pulse of mature surface and extracellular sites. Assume "
        "equal capture times of 1 T at unit amounts, a 2 T bound lifetime "
        "and one T for each subsequent step at unit ATP and adaptor. "
        "Retain HGF in marked and internalized sets."
    )
    ligand: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    limit = parameter(3 / T, nonnegative=True)
    ligand_access = share(ligand, capacity=limit * ligand, grant=proportional)
    bound_access = share(bound, capacity=limit * bound, grant=proportional)
    # Phospho-MET is drawn by uptake here and by GRB2:SOS1 and MUC20 capture
    # in l06_muc20, so its one policy sits with its owner.
    marked_access = share(marked, capacity=limit * marked, grant=proportional)
    hold = cycle(rate=capture * ligand * scaffold,
                 per_cycle=[spend(1, ligand), spend(1, scaffold), form(1, held)])
    free = cycle(rate=release * held,
                 per_cycle=[spend(1, held), form(1, ligand), form(1, scaffold)])
    bind = cycle(rate=capture * ligand * receptor,
                 per_cycle=[spend(1, ligand), spend(1, receptor), form(1, bound)])
    dissociate = cycle(rate=release * bound,
                       per_cycle=[spend(1, bound), form(1, ligand), form(1, receptor)])
    mark = cycle(rate=activity * bound * atp,
                 per_cycle=[spend(1, bound), spend(1, atp), form(1, marked), form(1, adp)],
                 publish_extent=True)
    uptake = flow(source=marked, target=internal, rate=entry * pit * marked)


hgf, srpx2, held, met, bound, marked, internal = (
    cell.stock(cytosol, name, U) for name in (
        "external_hgf", "external_srpx2", "srpx2_hgf", "surface_met",
        "met_hgf", "phospho_met_hgf", "internal_met_hgf",
    )
)
partition = GrowthFactorPartition(ligand=hgf, scaffold=srpx2, held=held, receptor=met,
                                  bound=bound, marked=marked, pit=pit, internal=internal,
                                  atp=atp_c, adp=adp_c)
# Free surface MET is drawn by HGF binding here and by the unliganded
# loss added with its MeCP2-dependent supply in l07_mecp2_met.
parts: tuple[Component, ...] = (partition, Access(pool=met).named("surface_met_access"))
# Supply HGF and MET together and vary SRPX2. No such cohort in the reference.
start: dict[Stock, Quantity] = {s: 0 * U for s in (hgf, srpx2, held, met, bound, marked, internal)}

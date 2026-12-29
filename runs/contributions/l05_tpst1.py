"""Use the existing TPST client pulse for one tracked proCCK site.

O60507 RHEA:16801. PMID 17028309 reports human isoform differences.
Sasaki et al., Mol Endocrinol 2007 Fig 5C/D, observed comparable TPST1
and TPST2 sulfation of CCK peptides. Borrow that comparison from mouse
for the tyrosine retained in CCK-8. Exclude two propeptide sites, and
assume a Golgi-luminal client under permissive processing conditions.

Compare matched ER proCCK with and without TPST1 while leaving TPST2
intact. Count one PAP per modified client plus all other PAPS uses.
Follow the sulfated subset into ILDR1-sensitive stores. One vesicle load
U is defined as one cohort U of peptide. The untracked propeptide ends
leave during processing. No claim that only sulfated hormone can exit.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions import l02_gal3st1 as golgi
from runs.contributions.l08_ildr1 import stored
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HormoneSupply(Component):
    source = (
        "Assume two client pools/T available for sulfation. Enable "
        "processing at 0.5/T for a 2 T combined cleavage, amidation "
        "and packaging delay only when the input represents proCCK."
    )
    client: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    stores: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(client, capacity=ceiling * client, grant=proportional)
    processing = parameter(0 / T, nonnegative=True)
    package = flow(source=modified, target=stores, rate=processing * modified, publish_total=True)


active = cell.stock(cytosol, "golgi_tpst1", U)
transfer = golgi.Sulfation(active=active, donor=golgi.paps, spent=golgi.pap,
                           acceptor=golgi.cargo, product=golgi.modified).named("tpst1")
storage = HormoneSupply(client=golgi.cargo, modified=golgi.modified, stores=stored)
supply = synthesis(active, 0.02 * U / T, source="Match TPST2 steady Golgi delivery at 1 U.")
loss = degradation(active, 0.02 / T, source="Borrow TPST2 50 T lifetime.")
parts: tuple[Component, ...] = (transfer, storage, supply, loss)
start: dict[Stock, Quantity] = {active: 1 * U}

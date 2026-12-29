"""R-HSA-9824582. PMID 29295999 and 31399133 motivate ERK2
phosphorylation of SOX10 and reduced recruitment. Transfer the
direction to a conditional melanocyte pulse. Assume T240 then T244
at the nuclear ERK encounter. Each step uses one ATP. Phosphorylated
SOX10 waits off DNA in this limiting case. No SUMO dependence inferred.

PMID 10942418 supports cooperative MITF activation with PAX3.
Add a SOX10-responsive increment to the existing effective PAX3
route. At equal PAX3 compare promoter occupancy and MITF transcript
output with fixed ERK2 and varying phosphorylation rate. Count one
PAX3 and one SOX10 per paired site, returning the PAX3 site on exit.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l05_foxd3 as pax, l05_mitf as m, l05_mitf_gsk as mark
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_dusp1 import marked as erk
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


free, first, dual, occupied = (cell.stock(nucleus, name, U) for name in (
    "available_sox10", "sox10_pt240", "sox10_pt240_pt244", "mitf_m_pax3_sox10",
))
parts: tuple[Component, ...] = (
    *(mark.MitfKinase(enzyme=erk, before=before, after=after, atp=mark.atp_c, adp=mark.adp_c).named(label)
      for before, after, label in ((free, first, "sox10_t240"), (first, dual, "sox10_t244"))),
    pax.PaxBinding(factor=free, vacant=pax.occupied, bound=occupied).named("sox10_pax3_pair"),
    Access(pool=pax.occupied).named("pax3_site_access"),
    # Retain the PAX3 weight and add one basal weight on dual occupancy.
    pax.PaxOutput(site=occupied, active=m.ac.productive, opened=m.ac.opened, closed=m.ac.closed,
                  actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=pax.locus.rna).named("sox10_pax3_tx"),
    m.PmelOutput(bound=occupied, opened=m.ac.opened, closed=m.ac.closed, productive=m.ac.productive,
                 actb=m.tx.actb_available, aldh2=m.tx.aldh2_available, rna=pax.locus.rna).named("sox10_increment"),
    synthesis(free, 0 * U / T, source="Optional nuclear SOX10 arrival."),
    Access(pool=free).named("sox10_access"),
    Access(pool=first).named("sox10_pt240_access"),
    *(degradation(s, 0.1 / T, source="Borrow PAX3 free lifetime.") for s in (free, first, dual)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, first, dual, occupied)}

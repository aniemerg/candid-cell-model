"""O94929 ABLIM3. The same headpiece contact as its paralogue, on the
same polymer, but with its own measured lifetime, so the two differ in
how much occupancy a given supply buys.

Which site is limiting. The record gives ABLIM3 the same two
observations as ABLIM1: GO:0051015 actin filament binding (IBA) and
GO:0001725 stress fiber localization (IDA, PMID 22684256), with
"May act as scaffold protein" as the function lead and no partner named
for the LIM domains. ABLIM3 carries the same C-terminal dematin-like
module as the abLIM protein that PMID 9245787 characterized, so the
binding site modelled is that module, the contact class and both rates
are those of l01b_ablim1 unchanged, and no scaffolding is asserted here
either. The paralogues are kept as separate pools, as this cell keeps
MYOM1 and MYOM2 or the actin isoforms, because they are separate genes
with separate amounts, not because any difference in binding is known:
that difference is an unknown, not a zero.

What differs, and what another component sees. ABLIM3 has a measured
half-life where ABLIM1 has none, so its loss is measured rather than
borrowed and the two pools drain at different rates from the same kind
of pulse. Both spend actb_filament_subunits while bound, the pool whose
proportional ceiling l01_gfap_plec declares, so ABLIM3 competes with
ABLIM1, the fascin arms, nexilin and the other side-binders for
subunits, and returns each on release. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l01b_ablim1 import HeadpieceContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis

# Measured: non-dividing primary human hepatocyte half-lives (Mathieson
# et al., PMID 29449567, Data 2 row 5571): ABLIM3 26.778 h and 25.277 h.
# Mean on this cell's 10 min per T clock, the mapping l03_gfm2 and
# l12_cdhr2 use. Hepatocytes are not a stress-fiber-rich context, so the
# tissue is borrowed; the rate is applied once, to the free pool, with a
# bound protein protected as for the other side-binders.
free = cell.stock(cytosol, "free_ablim3", U)
bound = cell.stock(cytosol, "stress_fiber_ablim3", U)
parts: tuple[Component, ...] = (
    HeadpieceContact(receptor=free, sites=filament, occupied=bound).named("l01b_ablim3_filament"),
    Access(pool=free).named("l01b_free_ablim3_access"),
    synthesis(free, 0 * U / T,
              source="Optional ABLIM3 pulse, off by default, as for ABLIM1. No copy number "
                     "in the hepatocyte table and no Translation makes it yet."),
    degradation(free, 0.693147 / (26.0275 * 6 * T),
                source="PMID 29449567 Data 2 row 5571, ABLIM3 26.778 and 25.277 h in "
                       "non-dividing primary human hepatocytes, mean at 10 min per T; "
                       "see the note above. The only loss of ABLIM3."),
)
# Compare occupancy of the two paralogues and the subunits left to
# fascin and nexilin across matched ABLIM1 and ABLIM3 pulses. Each bound
# state holds one protein and one subunit, counted once in each balance.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

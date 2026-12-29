"""O14639 ABLIM1. The supported site is the C-terminal actin-binding
module, and a filament subunit it occupies is one fewer for the other
side-binders of the same polymer.

Which site is limiting. PMID 9245787 (Roof et al. 1997, J Cell Biol;
molecular characterization of abLIM) describes the protein as four LIM
domains ahead of a C-terminal dematin-like, villin-headpiece-type
domain, and it is that C-terminal module, not the LIM domains, that
carries the actin binding. The record's GO:0051015 actin filament
binding (IBA) and GO:0001725 stress fiber localization (IDA,
PMID 22684256) agree on where the protein sits. So the limiting element
modelled here is the accessible filament side-site, and the headpiece
contact is the only binding this file asserts.

Not asserted. The function lead, "May act as scaffold protein (By
similarity)", names no partner for the LIM domains, so no scaffolding
consequence is written: the LIM partners are an unknown, not a zero.
Neither is any effect on filament growth, severing, bundling or
stability claimed from occupancy.

What another component sees. actb_filament_subunits is the shared
polymer this cell uses as the proxy for accessible sides, and the other
side-binders spend it: the fascin arms of l01_fscn1, nexilin in
l01_nexn, the tonofilament interface and the cortical routes, with the
proportional ceiling declared once in l01_gfap_plec. One subunit per
bound ABLIM1 is taken from that pool while bound and returned on
release, so recruitment lowers what those can bind and release restores
it. The reading is occlusion of one side-site per protein, which is how
this cell already counts nexilin and fascin contacts, rather than a
measured footprint. Implemented here, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class HeadpieceContact(TransContact):
    source = (
        "Reuse the cell's reversible 1:1 encounter arithmetic unchanged, "
        "1/(U T) at unit partners and a 2 T mean residence, the same terms "
        "the nexilin and fascin contacts use on this polymer, so ABLIM1 "
        "competes with them on equal footing rather than by assumption. No "
        "affinity is measured for the headpiece contact in the cited "
        "record, and PMID 22684256 is a localization result, not a rate. "
        "Assumed: one occluded subunit per bound protein and no "
        "cooperativity along a filament."
    )


free = cell.stock(cytosol, "free_ablim1", U)
bound = cell.stock(cytosol, "stress_fiber_ablim1", U)
parts: tuple[Component, ...] = (
    HeadpieceContact(receptor=free, sites=filament, occupied=bound).named("l01b_ablim1_filament"),
    Access(pool=free).named("l01b_free_ablim1_access"),
    synthesis(free, 0 * U / T,
              source="Optional ABLIM1 pulse, off by default, so the reference cell's actin "
                     "bookkeeping is unchanged until it is supplied. No copy number for "
                     "ABLIM1 in the hepatocyte table and no Translation makes it yet: the "
                     "amount is unknown and not zero."),
    degradation(free, 0.05 / T,
                source="Borrow the 20 T free lifetime this cell uses for unassembled "
                       "cytoskeletal partners. A bound ABLIM1 is protected, as for the "
                       "other side-binders."),
)
# Compare fascin bridges, nexilin contacts and free filament subunits
# across ABLIM1 pulses at a matched ACTB supply. Each bound state holds
# one ABLIM1 and one subunit, counted once in each balance.
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}

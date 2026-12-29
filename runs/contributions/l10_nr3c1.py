"""Cortisol-bound GR competes for the SMRT-HDAC3 phosphoprotein pulse.

Supply GR and negative element sets with phospho-HDAC3 and cortisone.
Compare free HDAC3-dependent erasure across SUMO1 inputs. Each recruited
site holds one intact phosphocomplex unavailable to PP4 or bulk H3.
Count cortisol in liganded, tagged and repressed states, SUMO1 in both
latter states. Follow one tagging pulse before receptor recycling.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pp4 import hdac3_p
from runs.contributions.l08_hsd11b1 import cortisol
from runs.contributions.l09_arf import charged, free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CortisolBinding(NucleosomeContact):
    source = (
        "Assume rapid steroid diffusion from l08_hsd11b1 across the ER "
        "and lump nuclear entry with occupancy of a negative response "
        "element. Borrow l10_pgr binding of 1/(U T) and 2 T residence."
    )


class GrTransfer(Component):
    source = (
        "Reactome R-HSA-4341025. PMID 26712002 supports human GR "
        "Lys293 modification for direct repression at inverted-repeat "
        "negative elements. One charged UBC9 per hormone-bound GR. "
        "Assume 1/(U T) transfer with unresolved E3 availability."
    )
    receptor: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=activity * receptor * donor,
                per_cycle=[move(1, receptor, tagged), move(1, donor, spent)],
                publish_extent=True)


class SmrtCapture(NucleosomeContact):
    source = (
        "PMID 26712002. Select SMRT-HDAC3 from alternative complexes. "
        "Assume active S424-phosphorylated species with 2 T residence "
        "and excess local substrate. No gene-specific erasure rate inferred."
    )


waiting = cell.stock(nucleus, "nr3c1_negative_site_sets", U)
occupied = cell.stock(nucleus, "cortisol_nr3c1_negative_site", U)
marked = cell.stock(nucleus, "sumo1_cortisol_nr3c1", U)
repressed = cell.stock(nucleus, "sumo1_nr3c1_smrt_hdac3p", U)
parts: tuple[Component, ...] = (
    CortisolBinding(reader=cortisol, free=waiting, bound=occupied),
    GrTransfer(receptor=occupied, tagged=marked, donor=charged, spent=free),
    SmrtCapture(reader=hdac3_p, free=marked, bound=repressed),
    Access(pool=cortisol).named("cortisol_access"),
    Access(pool=occupied).named("nr3c1_occupied_access"),
    Access(pool=hdac3_p).named("smrt_hdac3p_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (waiting, occupied, marked, repressed)}

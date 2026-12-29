"""A GMEB-sensitive component of the same SLC6A3 transcription budget.

Q9Y692, PMID 31046799 Fig 3. Mouse midbrain RNA and accessibility
data support positive dependence of Dat on Gmeb1. Use one effective
responsive state in a conditional human neuronal cohort. Choose
GMEB1:GMEB2 (PMID 10386584) as the competent unit. Neither direct
occupancy in vivo nor a requirement for GMEB2 at this locus is proven.
Assume alternative routes to a productive footprint rather than
inferring any physical displacement of NR4A2.

Vary GMEB2 at fixed GMEB1 and limiting NR4A2. Follow existing nuclear
RNA export, translation and DAT available for trafficking. One of
each factor per free or docked pair. Include the docked state in the
0.001 U SLC6A3 site balance. No extra template weight.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_nr4a2 as dat, transcription as tx
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class GmebPair(NucleosomeContact):
    source = "Assume 1/(U T) pairing and 2 T residence matching NR4A2 promoter exchange."


class GmebOutput(dat.DatOutput):
    source = "PMID 31046799. Borrow NR4A2 completion weight per responsive site."


one, two, pair, bound = states = tuple(cell.stock(nucleus, k, U) for k in (
    "free_gmeb1", "free_gmeb2", "gmeb1_gmeb2", "slc6a3_gmeb_pair",
))
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
parts: tuple[Component, ...] = (
    *(rule for s in (one, two) for rule in (
        pt.synthesis(s, 0 * U / T, source="Optional nuclear GMEB input."),
        pt.degradation(s, 0.1 / T, source="Assume 10 T free lifetime."),
    )),
    GmebPair(reader=one, free=two, bound=pair),
    dat.NurrBinding(free=pair, vacant=dat.vacant, bound=bound, opened=ac.opened,
                    closed=ac.closed).named("gmeb_dat_site"),
    GmebOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
               available=bound, message=dat.message),
    *(RemodelerAccess(pool=s).named(f"gmeb_access_{i}") for i, s in enumerate((one, two, pair, dat.vacant))),
)

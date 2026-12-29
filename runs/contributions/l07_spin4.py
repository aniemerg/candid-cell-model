"""Partition nuclear SPIN4 between H3K4me3 and H4K20me3.

Q56A73 PMID 36927955 Fig 2 reports chromatin partition and binding
to both modified peptides in an array. Assume exclusive recognition
per competent SPIN4 with equal affinities as a neutral starting point.
No nucleosome affinity, Wnt regulation or direct transcriptional
consequence inferred. Use pre-existing K20me3 sites reallocated from
an equal H4 site pulse, without assigning a K20 trimethylase.

At equal SPIN4 vary the K20me3 share. Follow K4me3 left for TCF19
and KDM5A and downstream FBP1 supply in a permissive reader setting.
Each contact holds one reader and one intact trimethyl mark. Include
both in their corresponding totals. Release restores reader access
without new SAM transfer. Conserve reader over a short binding pulse.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_phf8 import me3
from runs.nuclear_inventory import cell, nucleus


class SpinContact(NucleosomeContact):
    source = "PMID 36927955. Borrow 1/(U T) chromatin capture and 2 T dwell for both marks."


reader, k20, held3, held4 = states = tuple(cell.stock(nucleus, key, U) for key in (
    "nuclear_spin4", "available_h4k20me3", "spin4_h3k4me3", "spin4_h4k20me3",
))
parts: tuple[Component, ...] = (
    SpinContact(reader=reader, free=me3, bound=held3).named("spin4_k4"),
    SpinContact(reader=reader, free=k20, bound=held4).named("spin4_k20"),
    RemodelerAccess(pool=reader).named("spin4_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

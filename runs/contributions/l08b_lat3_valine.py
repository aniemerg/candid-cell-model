"""R-HSA-352103. LAT3 carries valine too, the last of its four substrates.

The record is LAT3-mediated uptake of large neutral amino acids, and its
one reference, PMID 12930836 (Babu et al. 2003, JBC), characterised human
SLC43A1 in Xenopus oocytes: electroneutral, sodium-independent
facilitated diffusion of L-leucine, L-isoleucine, L-valine and
L-phenylalanine, with transport at plasma concentrations dominated by a
low-affinity component. Three of those four are already carried on the
one surface LAT3 pool: leucine and isoleucine in l05_lat3, which declares
the carrier, and phenylalanine in l05_phe_delivery. Valine is the fourth
and was the only substrate of the record with no LAT3 leg, although the
cell holds both sides of it.

Evidence by kind. Measured: PMID 12930836 for valine being a substrate of
this carrier, in human protein expressed in oocytes, and for the
mechanism being facilitated diffusion with no sodium or counter-substrate
cost. Borrowed: every constant. The Lat3Transfer class of l05_lat3 is
instantiated unchanged, so valine moves on its 0.25/(U T) effective
permeability at unit carrier, half the illustrative LAT2 influx, and
under the same 2/T throughput cap on the bath pool, with equal bath and
cell volumes letting a U difference stand for a concentration difference.
Assumed: equal permeability for valine and the other three, which Babu
et al. do not report; the affinities differ between their substrates, so
this is the obvious place to separate them. Unknown, not zero: no Km is
converted here, and the low- and high-affinity components l05_lat3 notes
are still pooled into one low-occupancy term.

What changes and who sees it. The external valine pool of l08_b0at2
falls while the cytosolic valine of l05_dus2 rises, net transfer stops at
equality, and either direction is possible, as the record's uptake title
describes only the usual gradient. The bath pool was B0AT2's alone and
carried no allocation policy; the policy comes with the Lat3Transfer
class, so it is now shared between the sodium-coupled neuronal uptake
there and this facilitated leg, and a note at its declaration says where
that single policy lives. On the inside, VARS1 charges tRNA-Val in
l05_dus2 after DUS2 edits it, SLC25A44 in l03_slc25a44 carries valine to
the matrix for BCAT2 transamination and the BCKDH route, l10_bcat_val
draws the same pool, and l09_ubc counts it for translation. So a bath
valine pulse now reaches charged tRNA-Val and matrix branched-chain
oxidation through the same carrier that supplies leucine and isoleucine
for IARS1 and the elongation legs.

The carrier is shared and the legs are not. This is the approximation
worth naming: all four substrates read the same surface LAT3 amount but
each leg is first order in its own difference, so they neither compete
for the carrier nor trans-stimulate each other, and the combined
throughput of one LAT3 unit is overstated when several baths are loaded.
Babu et al. measured one carrier with four substrates, not four carriers.
Replacing this means giving the class one shared occupancy denominator
over all four differences, which would change the three existing legs as
well, so it belongs in l05_lat3 with its own comparison rather than here.
The carrier itself is read and retained, and l05_lat3 owns its stock, its
arrival and its loss, so changing LAT3 there moves all four cargoes.

Compare cytosolic valine, charged tRNA-Val and matrix branched-chain
input at matched DUS2 and VARS1 as bath valine varies, including zero,
and against a loaded leucine bath to show the missing competition.
Count valine across bath, free, charged, ternary and matrix pools.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l05_dus2 import valine
from runs.contributions.l05_lat3 import Lat3Transfer, lat3
from runs.contributions.l08_b0at2 import outside_val


# No new stock: the carrier, the bath pool and the cytosolic pool are all
# declared elsewhere, so this file declares nothing and starts nothing.
parts: tuple[Component, ...] = (
    Lat3Transfer(carrier=lat3, inside=valine, outside=outside_val).named("l08b_lat3_valine"),
)
start: dict[Stock, Quantity] = {}

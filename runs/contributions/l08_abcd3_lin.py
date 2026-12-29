"""MAR03013. Prefer ABCD3 over the reconstruction gene list.
PMID 24333844 human transporter complementation and PMC7829553
Fig 1B support long unsaturated substrates including C18:2.
Resolve net linoleoyl-CoA delivery with retained mature ABCD3.
The local free-acid FATP2 route remains separate.

At equal cytosolic C18:2 supply compare CPT1 and FADS2 demand
with peroxisomal C14:2 production as ABCD3 availability changes.
One ester goes inward per ATP converted to ADP and Pi. The two
local turns retain the n-6 chain plus two acetyl groups and
require two further peroxisomal CoA.
"""
from cellmodel import Component, Quantity, Stock
from runs.contributions.l03_linoleate_cpt import acyl as outer
from runs.contributions.l05_px_linoleate import acyl as inner
from runs.contributions import l06_thca_entry as entry


class LinoleoylDelivery(entry.EsterDelivery):
    source = (
        "Borrow ABCD3 dilute activation-independent net delivery "
        "coefficient 1/(U² T) at low combined load as in l06_thca_entry. "
        "One ATP per ester per GEM. Buffer water and protons and leave "
        "possible cleavage and reactivation unresolved."
    )


parts: tuple[Component, ...] = (
    LinoleoylDelivery(transporter=entry.abcd3, outer=outer, inner=inner,
                      donor=entry.atp_c, spent=entry.adp_c, pi=entry.phosphate_c),
)
start: dict[Stock, Quantity] = {}

"""R-HSA-9622367 specifies alternative p42 and p30 initiation.
Use one optional myeloid template pool. Split the usual 1/(U T)
initiation coefficient equally in the absence of an isoform ratio.
Scale mean elongation time with reported mass (35.9 and 25.5 kDa)
assuming common residue density and speed. Assume rapid nuclear
entry. Each completion credits one protein and one free ribosome.

PMID 12242300 supports translational repression by RNA-binding
calreticulin. Compare matched transcript pulses with and without
cytosolic calreticulin for free 80S and both nuclear products.
One effective occupancy prevents new starts on the held fraction.
Exclude ER luminal calreticulin and close the RNA and reader pools.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


message, reader, held, busy42, busy30 = (
    cell.stock(cytosol, key, U) for key in
    ("cebpa_message", "rna_binding_calr", "calr_cebpa", "cebpa_p42_engaged", "cebpa_p30_engaged")
)
p42 = cell.stock(nucleus, "cebpa_p42", U)
p30 = cell.stock(nucleus, "cebpa_p30", U)
parts: tuple[Component, ...] = (
    # Borrow cap partner 2/(U T) capture and 0.5/T release.
    CapPartner(cap=message, partner=reader, occupied=held).named("calr_cebpa_capture"),
    # The message is now drawn by calreticulin capture here and by the
    # decay that came with its PPARgamma source in l07_cebpa_pparg, so
    # its one sharing policy sits here with the owner.
    Access(pool=message).named("cebpa_message_access"),
    tr.Translation(message=message, free=tr.free, engaged=busy42, product=p42,
                   loading=0.5 / (U * T)).named("translate_cebpa_p42"),
    tr.Translation(message=message, free=tr.free, engaged=busy30, product=p30,
                   loading=0.5 / (U * T), turnover=(35.9 / 25.5) / T).named("translate_cebpa_p30"),
    degradation(p42, 0.1 / T, source="Assume 10 T nuclear lifetime as for LXR alpha."),
    degradation(p30, 0.1 / T, source="Assume equal isoform lifetimes."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, reader, held, busy42, busy30, p42, p30)}

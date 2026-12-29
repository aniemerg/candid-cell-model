"""R-HSA-5617881, PMID 23630040. Use the reported mammalian
CUL4-dependent turnover of HOXB4 as a conditional fate of the new
protein. Assume rapid nuclear entry and supply an already assembled
HOXB4-competent CUL4 activity. The recognition partner and paralog
are unresolved. This pool excludes CRBN and AMBRA1 assemblies.
Represent a disposal tag with one donor equivalent as in CRL4.
No additional first-order loss of HOXB4.

Compare equal RNA pulses with and without active ligase for shared
nuclear proteasome capacity and MEIS2 disposal. Each completed chain
is free, tagged, proteasome-engaged or in peptide equivalents.
One ribosome and one proteasome slot return per respective completion.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l09_crbn as crl, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


message, inactive, engaged = (
    cell.stock(cytosol, name, U) for name in ("hoxb4_message", "hoxb4_inactive", "hoxb4_ribosomes")
)
free, active, tagged, occupied, products = (
    cell.stock(nucleus, name, U) for name in (
        "available_hoxb4", "cul4_hoxb4_activity", "tagged_hoxb4", "proteasome_hoxb4", "hoxb4_peptides",
    )
)
parts: tuple[Component, ...] = (
    # Match HOXB1 4 T template lifetime, 1/(U T) loading and 1/T completion.
    tr.MessageDecay(message=message, inactive=inactive).named("hoxb4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=free).named("translate_hoxb4"),
    synthesis(active, 0 * U / T, source="Conditional competent ligase pulse."),
    degradation(active, 0.1 / T, source="Borrow 10 T CRL4 lifetime."),
    # Borrow CRBN tagging, delivery and disposal kinetics with identical donor units.
    crl.n.Tagging(ligase=active, donor=crl.n.nuclear_donor, client=free, tagged=tagged).named("tag_hoxb4"),
    crl.Delivery(extracted=tagged, available=crl.n.nuclear_slots, occupied=occupied).named("deliver_hoxb4"),
    crl.p.Process(bound=occupied, free=crl.n.nuclear_slots, products=products).named("process_hoxb4"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    message, inactive, engaged, free, active, tagged, occupied, products,
)}

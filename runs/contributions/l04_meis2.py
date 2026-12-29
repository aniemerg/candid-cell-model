"""O14770. PMID 12183364, vertebrate lens enhancer binding
and mouse expression support MEIS2 activation of Pax6. Apply to
a supplied human lens placode enhancer cohort, with MEIS1 and
other contacts buffered. Assume one MEIS2 per effective site,
protected from tagging until dissociation. Compare PAX6 RNA
export and translation at matched MEIS2 with differing CRBN
availability. Count MEIS2 on the enhancer as well as in existing
turnover states. Exclude unrelated HOX pulses in this context.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_adar2 import HostDelivery, tap
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l09_crbn import client
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


site, occupied, processed, loaded, protein = (cell.stock(nucleus, "pax6_" + key, U)
                                             for key in ("lens_site", "meis2", "processed", "tap", "protein"))
message, inactive, busy = (cell.stock(cytosol, "pax6_" + key, U)
                           for key in ("mrna", "inactive", "ribosomes"))
parts: tuple[Component, ...] = (
    # Borrow 1 T unit encounter, 2 T residence and 0.001 U
    # background locus weight as for MPZ. Rapid nuclear entry.
    PromoterBinding(free=client, vacant=site, bound=occupied, opened=ac.opened,
                    closed=ac.closed).named("pax6_meis2"),
    MNTTemplate(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=occupied, message=processed).named("pax6_transcription"),
    HostDelivery(nuclear=processed, receptor=tap.pair, loaded=loaded, message=message).named("pax6_export"),
    tr.MessageDecay(message=message, inactive=inactive).named("pax6_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=protein).named("pax6_translation"),
    degradation(protein, 0.1 / T, source="Assume 10 T free lifetime as for EGR2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    site, occupied, processed, loaded, protein, message, inactive, busy,
)}

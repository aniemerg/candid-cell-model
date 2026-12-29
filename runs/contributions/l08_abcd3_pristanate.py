"""MAR06775. PMID 11356164 and PMC7829553 support pristanate
activation and ABCD3 handling of branched substrates. Resolve only
the ER-side 2S pool supplied by ALDH3A2. The alternative peroxisomal
ALDH3A2 route retains its own ATP and FATP2a. Reuse the hepatic
ABCD3 dimer with existing turnover in l06_thca_entry.

Compare C11 ester delivery to CACT and peroxisomal ATP use across
ER and local aldehyde oxidation. Each ER branch C19 costs one
cytosolic ATP to AMP and PPi on activation and one to ADP and Pi
on delivery. Count one CoA ester with the chain. Assume effective
net transfer as for THCA, with cleavage and reactivation unresolved.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l05_fatp2 as er, l06_thca_entry as entry
from runs.contributions.l06_amacr import s
from runs.contributions.l10_pristanal import pristanate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PristanateLigation(er.MicrosomalLigation):
    source = (
        "Use dilute 0.25/(U³ T) activation as for local pristanate "
        "and microsomal palmitate, with buffered Mg and protons."
    )


class BranchedDelivery(entry.EsterDelivery):
    source = (
        "Assume dilute combined ABCD3 occupancy. Borrow THCA-CoA "
        "1/(U² T) coefficient and one ATP per inward delivery. "
        "Water and protons buffered."
    )


outer = cell.stock(cytosol, "pristanoyl_coa_2s", U)
parts: tuple[Component, ...] = (
    PristanateLigation(active=er.active, acid=pristanate, coenzyme=er.coa, ester=outer,
                       atp=er.atp_c, amp=er.amp, ppi=er.ppi),
    BranchedDelivery(transporter=entry.abcd3, outer=outer, inner=s,
                     donor=entry.atp_c, spent=entry.adp_c, pi=entry.phosphate_c),
)
start: dict[Stock, Quantity] = {outer: 0 * U}

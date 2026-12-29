"""PMC2614327. Transfer cooperative mouse myoblast promoter engagement
to a permissive human MYOD1 pulse. Paired-box occupancy assays included
Pax3 and Pax7. Isolate the Pax7 contribution with no added Pax3.

Vary PAX7 at matched FOXO3 and HEB beta. Follow catalase RNA versus
MYOG priming. Each productive promoter holds one FOXO3 and one PAX7,
which also occupies the intermediate. MYOD1 enters the existing chain
pool on rapid nuclear import and uses its existing loss. Leave its
optional preformed delivery at zero.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l04_foxo3 import foxo3
from runs.contributions.l07_myogenin import MyogenicSite, MyogenicOutput
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_myod1 import chain
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MyodCooperation(SkaPairing):
    source = (
        "PMC2614327. Assume sequential effective binding, PAX7 first "
        "then FOXO3. Borrow MyogenicSite 1/(U T) capture and 0.5/T "
        "escape for both. Collapse multiple footprints per promoter."
    )


pax7, site, bound, ready = (cell.stock(nucleus, key, U) for key in
    ("available_pax7", "myod1_site", "myod1_pax7", "myod1_pax7_foxo3"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in
    ("myod1_mrna", "inactive_myod1_mrna", "myod1_ribosomes"))
parts: tuple[Component, ...] = (
    MyogenicSite(free=pax7, vacant=site, bound=bound, opened=ac.opened, closed=ac.closed).named("myod1_site"),
    MyodCooperation(first=bound, second=foxo3, pair=ready),
    Access(pool=bound).named("myod1_site_access"),
    Access(pool=foxo3).named("free_foxo3_access"),
    Access(pool=pax7).named("pax7_access"),
    synthesis(pax7, 0 * U / T, source="Optional nuclear myoblast PAX7 delivery."),
    degradation(pax7, 0.1 / T, source="Assume 10 T free lifetime like MyoD."),
    MyogenicOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=ready, message=message).named("myod1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("myod1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_myod1"),
)
start: dict[Stock, Quantity] = {
    site: 0.001 * U, pax7: 0 * U, bound: 0 * U, ready: 0 * U,
    message: 0 * U, inactive: 0 * U, engaged: 0 * U,
}

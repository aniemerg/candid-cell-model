"""PMID 21288476. Extend neuronal Hu:LC1 association and the
simultaneous HuD RNA contact to a HuB-bound NEFM cohort. PMC316478
reports increased NF-M translation with Hel-N1 in human hNT2 cells.
Transfer the direction only to an optional neuronal pulse. Assume
equal translation for tethered and untethered HuB-bound templates,
twofold over basal. Keep templates stable during the short pulse.

Compare increased NEFM input at matched HuB and MAP1B for GAP43
tethering and shared ribosomes. Count one HuB and one template
in each occupied form, one processed MAP1B per tethered form and
one ribosome per engaged unit. Leave NF-M assembly unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l09_turnover import shared_draws
from runs.contributions import translation as tr
from runs.contributions.l05_cap import CapPartner, product
from runs.contributions.l07_gap43 import PlainInitiation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


hub, message, cargo, tethered, busy, nefm = states = tuple(
    cell.stock(cytosol, key, U) for key in (
        "available_elavl2", "nefm_message", "hub_nefm", "lc1_hub_nefm", "nefm_ribosomes", "soluble_nefm",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=cargo).named("hub_nefm_access"),
    # Borrow HuD RNA and LC1 capture rates, with 2 T residence.
    CapPartner(cap=message, partner=hub, occupied=cargo).named("hub_nefm_binding"),
    CapPartner(cap=product, partner=cargo, occupied=tethered, association=1 / (U * T)).named("lc1_hub"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=nefm,
                   loading=0.5 / (U * T)).named("nefm_translation"),
    *(PlainInitiation(message=template, free=tr.free, engaged=busy, loading=1 / (U * T)).named(name)
      for template, name in ((cargo, "hub_nefm_start"), (tethered, "lc1_hub_nefm_start"))),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}

parts = (*parts, *shared_draws(nefm))

"""PMID 18218628, NSC34 motor neuron model. Transfer the direction
of HuD-dependent Nova1 mRNA stabilization to an optional human
neuronal pulse. Treat HuD binding as reversible protection from
shortening. Hold initiation rate constant to isolate lifetime effects.
Fold nuclear entry into translation completion. Count new NOVA1 in
the existing effective NOVA1/2 pool for the AGRN splice decision.

Compare GAP43 occupancy and AGRN choice at fixed HuD with and without
NOVA1 template. Count one HuD per held message, one message through
free, bound, inactive and cleared states and one new NOVA1 for each
completed translation. Allow starts to finish after HuD departure.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_elavl4 as hud, l06_agrn as agrin, translation as tr
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


message, held, inactive, busy = (cell.stock(cytosol, key, U) for key in (
    "nova1_message", "hud_nova1", "nova1_inactive", "nova1_ribosomes",
))
parts: tuple[Component, ...] = (
    # Borrow GAP43 2/(U T) association, 2 T residence, 1/(U T) initiation.
    Access(pool=message).named("nova1_message_access"),
    CapPartner(cap=message, partner=hud.free, occupied=held).named("hud_nova1_binding"),
    tr.MessageDecay(message=message, inactive=inactive).named("nova1_decay"),
    tr.Translation(message=message, free=tr.free, engaged=busy, product=agrin.nova).named("nova1_translation"),
    hud.target.PlainInitiation(message=held, free=tr.free, engaged=busy,
                               loading=1 / (U * T)).named("nova1_protected_loading"),
    degradation(agrin.nova, 0.05 / T, source="Assume pooled nuclear NOVA mean lifetime 20 T as for HuD."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, held, inactive, busy)}

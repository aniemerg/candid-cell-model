"""Ubiquitinated EGFR also enters without clathrin on UIM adaptors.

At matched c-Cbl-tagged surface EGFR compare early endosomal receptor
and the cargo left for EPN3-AP2 pits with EPN1, Eps15R and Eps15
present or absent. Each held pair has one tagged receptor and one
adaptor. Entry returns the adaptor and keeps the ubiquitin package.
No AP2, clathrin or pit site is used. Count the receptor once across
surface, pairs and endosome. Implemented without execution. No
behavior here has been exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_eps15l1 import mobile as eps15l1
from runs.contributions.l09_spopl import client as eps15
from runs.contributions.l11_ubqln2 import epn1
from runs.contributions.l12_spry2 import sorted_cargo
from runs.contributions.l12_trak1 import early
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class UimCarriedEntry(Component):
    source = (
        "R-HSA-183072 outputs EPN1 Q9Y6I3 and EPS15L1 Q9UBC2. "
        "PMID 15701692 (measured): at low EGF the receptor is not "
        "ubiquitinated and enters almost only through clathrin. At "
        "higher EGF it is ubiquitinated and a substantial fraction "
        "enters by a clathrin-independent, lipid raft-dependent "
        "route. An EGFR/ubiquitin chimera enters only this way, and "
        "functional ablation of the three UIM proteins eps15, eps15R "
        "and epsin shows their role in it. PMID 12072436 the UIM of "
        "Eps15 and Eps15R. Give each UIM protein its own reversible "
        "pair with the l12_spry2 tagged receptor, so any one can "
        "carry it. Assume 1:1 pairs, the l11_epn1 1/(U T) encounter "
        "and 0.5/T escape, and 1/T entry into the l12_trak1 early "
        "endosomal receptor with the adaptor returned. Raft lipid "
        "dependence, dynamin and scission are not resolved. The "
        "surface_cholesterol of l03_osbpl2 is only a delivery tracer. "
        "The clathrin route of l09_epsin_egfr also reads the tag, so "
        "the two compete for tagged receptor. Untagged low-dose "
        "clathrin entry is outside both. Adaptor supply, loss and "
        "sharing stay with l11_ubqln2, l01_eps15l1 and l09_spopl. "
        "Hepatocyte EPN1 6.77e4 copies/cell (PMID 35579278 EV2 Tab3 "
        "row 10478) and half-lives 42.723 and 51.163 h (PMID 29449567 "
        "Data 2 row 1481) are not mapped to U or T. SH3GL1, listed "
        "for the event, is not assigned a step."
    )
    adaptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    pair = cycle(rate=binding * adaptor * cargo,
                 per_cycle=[move(1, cargo, held), spend(1, adaptor)])
    part = cycle(rate=off * held, per_cycle=[move(1, held, cargo), form(1, adaptor)])
    enter = cycle(rate=entry * held,
                  per_cycle=[move(1, held, inside), form(1, adaptor)], publish_extent=True)


routes = tuple(
    (label, adaptor, cell.stock(cytosol, label + "_ub_egfr", U))
    for label, adaptor in (("epn1", epn1), ("eps15l1", eps15l1), ("eps15", eps15))
)
parts: tuple[Component, ...] = tuple(
    UimCarriedEntry(adaptor=adaptor, cargo=sorted_cargo, held=held,
                    inside=early).named("l11_egfr_nce_" + label)
    for label, adaptor, held in routes
)
start: dict[Stock, Quantity] = {held: 0 * U for _, _, held in routes}

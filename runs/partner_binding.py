"""Reversible occupancy of a pre-existing protein by a translated partner.

One occupied U holds one equivalent of each participant. These are contact
equivalents, with no claim about the stoichiometry of a native assembly.
The occupied fraction is unavailable to uses drawing the free stock until
release. This competition and protection from free-chain loss are explicit
model assumptions. Binary interaction evidence alone says neither occurs
in a human cell. The original pool keeps its own start, supply and losses.
"""
from dataclasses import dataclass

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.elongation_parameters import completion
from runs.expression_inventory import cytosol
from runs.expression_sources import Delivery, message_path
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class Contact(Component):
    source = (
        "Assume a well-mixed reversible encounter. At 1 U free partner the "
        "reference association hazard and first-order dissociation both "
        "use the illustrative translation completion scale of 1/T. A lower "
        "encounter estimate divides association by four. Prompt exchange "
        "doubles release. No fitted binding constants or absolute time."
    )
    incoming: Stock = reads_amount(U)
    existing: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = cycle(
        rate=association * incoming * existing,
        per_cycle=[spend(1, incoming), spend(1, existing), form(1, occupied)],
        publish_extent=True,
    )
    dissociate = cycle(
        rate=release * occupied,
        per_cycle=[spend(1, occupied), form(1, incoming), form(1, existing)],
        publish_extent=True,
    )


@dataclass(frozen=True)
class Partner:
    parts: tuple[Component, ...]
    start: dict[Stock, Quantity]
    message: Stock
    entry: Component
    translation: tr.Translation
    contact: Contact


def partner(gene: str, peer: str, existing: Stock, *, nuclear: bool, ncpm: float,
            association: Quantity, release: Quantity, resident: bool) -> Partner:
    """Translate the new chain once and bind the same stock its peer already uses."""
    key = "partner_" + gene.lower() + "_"
    place = nucleus if nuclear else cytosol
    message = cell.stock(cytosol, key + "mrna", U)
    inactive = cell.stock(cytosol, key + "inactive_mrna", U)
    engaged = cell.stock(cytosol, key + "ribosomes", U)
    free = cell.stock(place, key + "free", U)
    occupied = cell.stock(place, key + "with_" + peer.lower(), U)
    # Human Protein Atlas hepatocyte RNA. Keep the whole-transcriptome
    # denominator. Assume 1 U per million nCPM and replace message at the
    # selected shortening hazard in MessageDecay.
    target = ncpm * U / 1_000_000
    # A resident start assumes unopposed initiation at 1 U free ribosomes,
    # complete delivery and a 20 T mean free lifetime. This is a scenario
    # amount. No bound partners or extra ribosomes are supplied initially.
    start = {message: target, inactive: 0 * U, engaged: 0 * U,
             free: 20 * target if resident else 0 * U, occupied: 0 * U}
    entry, decay = message_path(gene, key, message, inactive, target, start)
    delivery = ()
    product = free
    if nuclear:
        # Delivery at 1/T lumps maturation and nuclear entry. No assignment
        # to a particular import receptor is inferred from localization.
        product = cell.stock(cytosol, key + "new_chain", U)
        start[product] = 0 * U
        delivery = (Delivery(incoming=product, ready=free).named(key + "delivery"),)
    translation = tr.Translation(message=message, free=tr.free, engaged=engaged,
                                 product=product, turnover=completion(gene)).named(key + "translate")
    loss = degradation(free, 0.05 / T, source=(
        "Assume free protein persists for 20 T on "
        "average. Occupied protein must dissociate before retirement."
    ))
    access = Access(pool=free).named(key + "access")
    contact = Contact(incoming=free, existing=existing, occupied=occupied,
                      association=association, release=release).named(key + "contact")
    return Partner((entry, decay, translation, *delivery, loss, access, contact),
                   start, message, entry, translation, contact)

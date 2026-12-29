"""Conditional conductance of an already inserted CLIC5 cohort.

Compare NKCC1 availability and Na/K pump turnover under an initial
ion gradient with and without free filament. The source bilayer study
does not establish endogenous cell-surface abundance. Supply functional
channel equivalents explicitly. Track each ion across the two pools and
keep conducting plus inhibited channels fixed over the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.destinations import filament
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ActinInhibition(Component):
    source = (
        "Q9NZA1 and PMID 18028448 reconstituted mammalian CLIC5: "
        "reversible inhibition by cytosolic F-actin. Assume dilute "
        "nondepleting encounter, 1 T closure at unit polymer and 2 T "
        "recovery. Do not infer a stoichiometric binding site."
    )
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    close = flow(source=active, target=inhibited, rate=capture * active * actin)
    recover = flow(source=inhibited, target=active, rate=off * inhibited)


class IonPassage(Component):
    source = (
        "PMID 18028448 near equal Na, K and Cl permeability. Model "
        "independent symmetric fluxes at zero voltage with equal "
        "effective volumes, 0.05/T per unit channel as for PKD2 sodium."
    )
    channel: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    passage = parameter(0.05 / (U * T), nonnegative=True)
    enter = flow(source=outside, target=inside, rate=passage * channel * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=passage * channel * inside, publish_total=True)


active = cell.stock(cytosol, "inserted_clic5", U)
inhibited = cell.stock(cytosol, "actin_inhibited_clic5", U)
parts: tuple[Component, ...] = (
    ActinInhibition(active=active, inhibited=inhibited, actin=filament),
    IonPassage(channel=active, inside=chloride_in, outside=chloride_out).named("clic5_cl"),
    IonPassage(channel=active, inside=sodium_in, outside=sodium_out).named("clic5_na"),
    IonPassage(channel=active, inside=potassium_in, outside=potassium_out).named("clic5_k"),
)
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U}

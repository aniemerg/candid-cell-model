"""O14910 LIN7A retains basolateral BGT1 against endosomal uptake.

PMID 10228153 (Perego 1999), MDCK cells: the C-terminal PDZ target
of the GABA and betaine transporter BGT-1 binds LIN-7. Transporters
without the motif still reach the basolateral surface but are not
retained. They collect in an endosomal recycling compartment. A
competing peptide relocates the native transporter. Retention,
not targeting.

l08_bgt1 has one surface pool with no uptake. Add the missing
step. Unheld surface BGT1 enters a recycling endosome and returns.
A vacant LIN7A scaffold site from l08_lin7a holds one surface
BGT1, which stays at the surface and keeps transporting. Each
held transporter uses a site that Kir2.3, syndecan-2 and Mint1
cargo cannot, so the cargoes compete for LIN7A.

This changes l08_bgt1 pulses. Without LIN7A sites the equal
borrowed uptake and return rates leave about half the carrier
in endosomes. The MPP7 and DLG1 trimer is already in l11_mpp7
and is not repeated. LIN7A copies in hepatocytes (2.78e4, Niu
et al., PMID 35579278) show the scaffold is present there. The
owner's optional LIN7A input is kept and no U scale is derived.

Compare GABA uptake and endosomal BGT1 at equal carrier with
and without LIN7A sites. Total BGT1 is surface + held + endosomal.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l08_bgt1 import BgtOne, carrier
from runs.contributions.l08_lin7a import vacant
from runs.contributions.l08_taut import chloride_in, chloride_out, inside, outside
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_recycling import EndocyticRecycling
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BasolateralRetention(Component):
    source = (
        "PMID 10228153. Direction measured in MDCK cells. No rate was "
        "measured. Borrow the LIN7 site capture 1/(U T) and 4 T "
        "occupied lifetime from l08_lin7b, and the 0.4/T uptake of "
        "unretained Kir2.3 from l08_lin7a. Assume one transporter "
        "per site and no uptake while held. Clathrin and adaptor "
        "use are absorbed in the first-order uptake."
    )
    sites: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    turnover = parameter(0.4 / T, nonnegative=True)
    hold = cycle(rate=binding * sites * surface,
                 per_cycle=[spend(1, sites), spend(1, surface), form(1, held)],
                 publish_extent=True)
    let_go = cycle(rate=release * held,
                   per_cycle=[spend(1, held), form(1, sites), form(1, surface)])
    uptake = flow(source=surface, target=internal, rate=turnover * surface, publish_total=True)


class HeldBgtOne(BgtOne):
    source = (
        "Held BGT1 is at the surface. Assume the same transport law and "
        "constants as free surface BGT1 in l08_bgt1, 3 Na and 1 Cl per GABA."
    )


held = cell.stock(cytosol, "lin7a_retained_bgt1", U)
internal = cell.stock(cytosol, "endosomal_bgt1", U)
parts: tuple[Component, ...] = (
    BasolateralRetention(sites=vacant, surface=carrier, held=held,
                         internal=internal).named("l08_lin7a_bgt1_retention"),
    EndocyticRecycling(inside=internal, exposed=carrier).named("l08_bgt1_return"),
    HeldBgtOne(carrier=held, bath=outside, cyt=inside, na_o=sodium_out, na_i=sodium_in,
               cl_o=chloride_out, cl_i=chloride_in).named("l08_lin7a_held_bgt1_uptake"),
)
start: dict[Stock, Quantity] = {held: 0 * U, internal: 0 * U}

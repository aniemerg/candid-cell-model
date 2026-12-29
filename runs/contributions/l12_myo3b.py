"""Q8WXR4 sensory protrusion pulse. PMID 22264607 shows mutual
dependence of MYO3B and espin 1 for tip localization. Borrow the
WH2-dependent elongation effect of delivered espin 1 from MYO3A
(doi:10.1038/ncb1851). Assume shared ACTB reports accessible tracks.
No autonomous MYO3B targeting, kinase assignment or length estimate.

At fixed motor and actin, compare tip delivery and monomer demand with
and without espin. Both traveling and tip states contain one of each
partner. Released partners recycle. Tip growth moves one ACTB per event
from the same monomers used by other nucleators into the common polymer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EspinTransport(Component):
    source = __doc__
    motor: Stock = reads_amount(U)
    espin: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    tip: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    # Match MYO3A reference motor timescale and filament half effect.
    # One representative ATP turnover per delivery, buffered water.
    # Assume 1 T pairing and 2 T tip residence. At 1 U occupied tips
    # add the same growth request as destinations.Incorporation.
    limit = parameter(2 / T, nonnegative=True)
    access = share(motor, capacity=limit * motor, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    growth = parameter(0.6 / (U * T), nonnegative=True)
    load = cycle(rate=bind * motor * espin, per_cycle=[move(1, motor, loaded), spend(1, espin)])
    deliver = cycle(rate=travel * loaded * atp * polymer / (polymer + 1 * U),
                    per_cycle=[move(1, loaded, tip), move(1, atp, adp), form(1, pi)], publish_extent=True)
    release = cycle(rate=off * tip, per_cycle=[move(1, tip, motor), form(1, espin)])
    extend = flow(source=monomer, target=polymer, rate=growth * tip * monomer, publish_total=True)


motor, espin, loaded, tip = (
    cell.stock(cytosol, name, U) for name in (
        "free_myo3b", "free_espin_1", "myo3b_espin_1", "tip_myo3b_espin_1",
    )
)
parts: tuple[Component, ...] = (
    EspinTransport(motor=motor, espin=espin, loaded=loaded, tip=tip, polymer=filament,
                   monomer=actb_protein, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional free motor pulse with finite cargo."),
    degradation(motor, 0.05 / T, source="Assume 20 T free lifetime, bound protected."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (motor, espin, loaded, tip)}

"""Q6PIS1 RHEA:76279. PMID 35094660 supports Na-dependent
uptake of 10 nM tracer by human SLC23A3 in oocytes. The tracer
level does not establish Km or ion stoichiometry. Follow the RHEA
one-Na convention. Assume surface access to the shared bath without
assigning apical polarity or whole-kidney reabsorption.

Compare XDH-dependent NADH formation and Na/K pump use at fixed
external purine pulse with varied carrier. Count the same ring in
bath, free hypoxanthine, PNP-linked inosine, xanthine and urate,
allowing for other inputs. Every entry also moves one bath sodium.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_ada2 import base
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RenalPurineEntry(Component):
    source = (
        "Assume dilute tracer, maintained inward drive, negligible "
        "backflux during capture. Borrow 3 U Na half scale from NHE1. "
        "At unit carrier and reference Na match PNP unit encounter scale."
    )
    carrier: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    half = parameter(3 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    uptake = cycle(rate=activity * carrier * external * no / (half + no),
                   per_cycle=[move(1, external, internal), move(1, no, ni)], publish_extent=True)


surface = cell.stock(cytosol, "surface_slc23a3", U)
outside = cell.stock(cytosol, "external_hypoxanthine", U)
parts: tuple[Component, ...] = (
    RenalPurineEntry(carrier=surface, external=outside, internal=base, no=sodium_out, ni=sodium_in),
    synthesis(surface, 0 * U / T, source="Optional renal surface cohort."),
    degradation(surface, 0.1 / T, source="Assume NHE1 10 T membrane lifetime."),
)
start: dict[Stock, Quantity] = {surface: 0 * U, outside: 0 * U}

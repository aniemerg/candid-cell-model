"""Conditional intercalated disc delivery of a conserved Nav1.5 cohort.

R03 Q99959 644191, 644201, 644251 (ISS). PMID 24352520: reduced sodium
current in human iPSC-derived cardiomyocytes and reduced intercalated-disc
channel counts in a murine PKP2-deficient model. Use localization dependence
only. A closed channel cohort is a comparison condition, not an inference
about total expression. Distinguish this pore from the Nav1.6 cohort.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DiscDelivery(Component):
    source = (
        "Hypothesize that disc-localized PKP2 promotes transfer of competent "
        "channels from an intracellular reserve. Pool microtubule delivery "
        "and retention, allowing some PKP2-independent delivery. No direct "
        "tether stoichiometry. Assume half the PKP2 is junctional at steady "
        "state and a mean channel residence of 2 T. Current is approximated "
        "as a small duty-averaged inward flux, with no action potential."
    )
    mobile: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    reserve: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    recruitment = parameter(0.5 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    basal = parameter(0.1 / T, nonnegative=True)
    enhancement = parameter(0.8 / (U * T), nonnegative=True)
    retrieval = parameter(0.5 / T, nonnegative=True)
    # Assume one tenth of the Nav1.6 open permeability for time averaging.
    permeability = parameter(0.05 / (U * T), nonnegative=True)
    arrive = flow(source=mobile, target=local, rate=recruitment * mobile)
    leave = flow(source=local, target=mobile, rate=escape * local)
    insert = flow(source=reserve, target=surface, rate=(basal + enhancement * local) * reserve)
    retrieve = flow(source=surface, target=reserve, rate=retrieval * surface)
    admit = flow(source=outside, target=inside,
                 rate=permeability * surface * outside, publish_total=True)


mobile = cell.stock(cytosol, "pkp2_mobile", U)
local = cell.stock(cytosol, "pkp2_at_disc", U)
reserve = cell.stock(cytosol, "nav15_reserve", U)
surface = cell.stock(cytosol, "nav15_at_disc", U)
delivery = DiscDelivery(
    mobile=mobile, local=local, reserve=reserve, surface=surface, outside=sodium_out, inside=sodium_in,
)
parts: tuple[Component, ...] = (delivery,)
# Supply reserve for a cardiac pulse. Hold both protein totals fixed
# during redistribution and compare with alternative recruitment rates.
start: dict[Stock, Quantity] = {mobile: 1 * U, local: 0 * U, reserve: 0 * U, surface: 0 * U}

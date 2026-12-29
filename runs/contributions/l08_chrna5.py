"""P30532 RHEA:29671. PMID 20881005, CPX-210. Choose one
neuronal alpha3-beta4-alpha5 population. Count two alpha3/beta4
pairs per accessory alpha5. Model the two canonical agonist sites
and no independent alpha5 pore. Supply extracellular ACh without
the separate endplate cohort.

Compare PMCA and sodium pump demand at equal paired-subunit and
ligand pulses, varying alpha5. Each open pentamer holds two ACh.
Include both channel states in chain totals over this closed pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out
from runs.contributions.l11_chrne import CationCurrent, ligand
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuronalPentamer(Component):
    source = (
        "Assume assembly including delivery in 1 T at two pairs and unit "
        "alpha5. Borrow endplate 4/T gate rates at unit ligand and Na/K "
        "transfer. Use a smaller illustrative calcium tracer coefficient "
        "of 0.02/(U T), without inferring current fractions. Fixed drive."
    )
    pair: Stock = reads_amount(U)
    accessory: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ach: Stock = reads_amount(U)
    ca_i: Stock = reads_amount(U)
    ca_o: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * U * T), nonnegative=True)
    opening = parameter(4 / (U * U * T), nonnegative=True)
    closing = parameter(4 / T, nonnegative=True)
    permeability = parameter(0.02 / (U * T), nonnegative=True)
    assemble = cycle(rate=assembly * accessory * pair * pair,
                     per_cycle=[spend(1, accessory), spend(2, pair), form(1, closed)])
    bind = cycle(rate=opening * closed * ach * ach,
                 per_cycle=[move(1, closed, opened), spend(2, ach)])
    release = cycle(rate=closing * opened, per_cycle=[move(1, opened, closed), form(2, ach)])
    ca = flow(source=ca_o, target=ca_i, rate=permeability * opened * ca_o, publish_total=True)


pair = cell.stock(cytosol, "chrna3_chrnb4_pair", U)
alpha5 = cell.stock(cytosol, "available_chrna5", U)
closed = cell.stock(cytosol, "closed_cpx210", U)
opened = cell.stock(cytosol, "open_cpx210", U)
route = NeuronalPentamer(pair=pair, accessory=alpha5, closed=closed, opened=opened,
                         ach=ligand, ca_i=calcium, ca_o=bath)
current = CationCurrent(opened=opened, na_i=sodium_in, na_o=sodium_out,
                        k_i=potassium_in, k_o=potassium_out).named("cpx210_current")
parts: tuple[Component, ...] = (route, current)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, alpha5, closed, opened)}

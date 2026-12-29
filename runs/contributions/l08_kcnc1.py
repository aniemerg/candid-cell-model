"""P48547 RHEA:29463. Optional presynaptic Kv3.1b homotetramers.
PMID 16595659 supports PKC contributions to Ser503 phosphorylation
in auditory neurons and transfected cells. PMC3137660 supports
reduced K current after phosphorylation. Isolate a PKC epsilon
component, separate from nuclear PKC alpha and delta.

Compare potassium recycling by Na/K ATPase at matched surface Kv3.1b
after a PLC pulse with and without available kinase. Count one effective
phosphate per marked tetramer. Ignore other sites, channel removal
and reversal of marking during this short depolarized window.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l05_bdkrb2 import dag
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Kv31b(Component):
    source = (
        "Assume mature kinase activated by surface DAG without "
        "appreciable depletion. Borrow TRPC3 lipid scale. Choose 1/T "
        "marking at unit ATP and active kinase. Average opening at "
        "fixed outward drive and use Kv1.5 permeability, halved for "
        "the modified cohort. Buffer Mg and protons."
    )
    kinase: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    unmarked: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    residual = parameter(0.5, within=(0, 1))
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _active = kinase * signal / (signal + 0.5 * U)
    modify = cycle(rate=activity * _active * unmarked * donor,
                   per_cycle=[move(1, unmarked, marked), move(1, donor, spent)], publish_extent=True)
    efflux = flow(source=inside, target=outside, rate=permeability * (unmarked + residual * marked) * inside,
                  publish_total=True)


kinase = cell.stock(cytosol, "mature_prkce", U)
surface = cell.stock(cytosol, "surface_kv31b", U)
marked = cell.stock(cytosol, "surface_kv31b_ps503", U)
route = Kv31b(kinase=kinase, signal=dag, unmarked=surface, marked=marked, donor=atp_c,
              spent=adp_c, inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (
    route,
    synthesis(kinase, 0 * U / T, source="Optional mature kinase pulse."),
    degradation(kinase, 0.1 / T, source="Borrow PRKCA 10 T mean lifetime."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U, surface: 0 * U, marked: 0 * U}

"""Q9UBR1 GO:0003837 EXP 736823–5. PMID 11508704 recombinant
human liver UPB1: Hill coefficient 2.0 for N-carbamoyl-beta-alanine.
Borrow that exponent only. The C3 beta-alanine product can compete
with GABA through mitochondrial ABAT (UniProt P80404 specificity).
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_abat import plp, pmp
from runs.contributions.l03_bbox1 import gas
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class UreidoCleavage(Component):
    source = (
        "Assume buffered water, midpoint at 0.5 U and one maximum turnover "
        "per T. Borrow GABA entry timescale without implying shared carrier. "
        "Set beta-alanine half-reaction to half GABA reference rate. The "
        "existing PMP half-cycle supplies glutamate and restores PLP."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    co2: Stock = reads_amount(U)
    ammonium: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    aminated: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    entry = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * T), nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * enzyme * substrate * substrate / (half * half + substrate * substrate),
        per_cycle=[spend(1, substrate), form(1, beta), form(1, co2), form(1, ammonium)],
        publish_extent=True,
    )
    deliver = flow(source=beta, target=imported, rate=entry * beta)
    donate = cycle(rate=transfer * imported * acceptor,
                   per_cycle=[move(1, imported, aldehyde), move(1, acceptor, aminated)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_upb1", U)
substrate = cell.stock(cytosol, "carbamoyl_beta_alanine", U)
beta = cell.stock(cytosol, "beta_alanine", U)
ammonium = cell.stock(cytosol, "ammonium", U)
imported = cell.stock(matrix, "beta_alanine", U)
aldehyde = cell.stock(matrix, "malonate_semialdehyde", U)
route = UreidoCleavage(enzyme=active, substrate=substrate, beta=beta, co2=gas,
                       ammonium=ammonium, imported=imported, acceptor=plp, aminated=pmp,
                       aldehyde=aldehyde)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced competent assembly at one U.")
loss = degradation(active, 0.05 / T, source="Borrow 20 T lifetime from ABAT model.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {
    active: 1 * U, substrate: 0 * U, beta: 0 * U, ammonium: 0 * U, imported: 0 * U, aldehyde: 0 * U,
}

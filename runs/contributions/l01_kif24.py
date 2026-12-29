"""S/G2 distal centriole pulse. Use the active NEK2 inventory with
mitotic KMN input off. Supply only exposed extension dimers, excluding
these from bulk polymer. Compare resting dimer return and subsequent
IFT74 substrate at equal motor but varying active NEK2. Count one
alpha-GTP and beta-GDP per dimer until l01_tbcd exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_tbcd import resting
from runs.contributions.l07_nek2 import nek2
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DistalShortening(Component):
    source = (
        "PMID 26290419, recombinant KIF24 fragment after NEK2 coexpression "
        "showed over twofold increased depolymerization. Approximate with "
        "twofold activity at fixed end exposure. Assume one effective mark "
        "at l07_nek2 unit transfer rate and one ATP per released dimer "
        "as in l01_kif2a. Set activated rate equal to KIF2A. No mature "
        "axoneme disassembly or extra beta-GTP hydrolysis."
    )
    kinase: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    extension: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(basal, capacity=limit * basal, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    activity = parameter(0.5 / (U * U * T), nonnegative=True)
    gain = parameter(2, nonnegative=True)
    activate = cycle(rate=transfer * kinase * basal * atp,
                     per_cycle=[move(1, basal, marked), move(1, atp, adp)], publish_extent=True)
    shorten = cycle(rate=activity * (basal + gain * marked) * extension * atp,
                    per_cycle=[move(1, extension, released), move(1, atp, adp), form(1, pi)],
                    publish_extent=True)


basal = cell.stock(cytosol, "centriolar_kif24", U)
marked = cell.stock(cytosol, "nek2_marked_kif24", U)
extension = cell.stock(cytosol, "distal_centriolar_extension_dimers", U)
parts: tuple[Component, ...] = (
    DistalShortening(kinase=nek2, basal=basal, marked=marked, extension=extension,
                      released=resting, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(basal, 0 * U / T, source="Optional distal motor supply."),
    degradation(basal, 0.05 / T, source="Borrow KIF2A lifetime."),
    degradation(marked, 0.05 / T, source="Assume equal retirement with retained phosphate."),
)
start: dict[Stock, Quantity] = {basal: 0 * U, marked: 0 * U, extension: 0 * U}

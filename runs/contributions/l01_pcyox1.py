"""Compare PRDX5 turnover with and without free lysosomal farnesylcysteine.

A pulse represents completed proteolysis and ester removal. Keep intact
ICMT substrates separate. Product cysteine plus residual substrate counts
sulfur, and farnesal plus residual substrate counts C15 groups. Each
cleavage consumes one shared oxygen and generates one peroxide.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l10_maoa import oxygen
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PrenylOxidation(Component):
    source = (
        "Q9UHG3 row 743454, RHEA:53892. PMID 11078725 supports bound FAD "
        "and aldehyde plus peroxide products. PMID 12186880 supports a "
        "sequential human reaction. Assume dilute substrates, buffered "
        "water and rapid oxygen exchange with cytosol. Borrow 1/T per "
        "site at unit inputs, 2/T oxygen ceiling from AMACR model scale. "
        "Assume net peroxide escape into a scavenging sink over 1 T."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    export = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(gas, capacity=ceiling * gas, grant=proportional)
    cleave = cycle(
        rate=activity * enzyme * substrate * gas,
        per_cycle=[spend(1, substrate), spend(1, gas), form(1, amino), form(1, aldehyde), form(1, lumen)],
        publish_extent=True,
    )
    escape = flow(source=lumen, target=outside, rate=export * lumen, publish_total=True)


active = cell.stock(lysosome, "fad_pcyox1", U)
substrate = cell.stock(lysosome, "farnesylcysteine", U)
cysteine = cell.stock(lysosome, "cysteine", U)
farnesal = cell.stock(lysosome, "farnesal", U)
peroxide = cell.stock(lysosome, "hydrogen_peroxide", U)
route = PrenylOxidation(
    enzyme=active, substrate=substrate, gas=oxygen, amino=cysteine,
    aldehyde=farnesal, lumen=peroxide, outside=cytosolic,
)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume unit steady FAD-loaded delivery."),
    degradation(active, 0.05 / T, source="Illustrative 20 T active lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U, substrate: 0 * U, cysteine: 0 * U, farnesal: 0 * U, peroxide: 0 * U}

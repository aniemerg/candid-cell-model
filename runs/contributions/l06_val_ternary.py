"""Compare DUS2 supply at equal Val and RNA. Count U20 and D20 through
free, charged and factor-bound states. Each new D20 costs one NADPH in
l05_dus2. Do not repeat that reaction or assume a decoding advantage.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l05_dus2 as val
from runs.contributions.l02_eef1a1 import loaded
from runs.contributions.l06_iars1 import TernaryRecruitment
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ValineAccess(Component):
    source = (
        "Q9NX74 PMID 38680565 Val substrate. Assume mature unedited "
        "acceptors compete with DUS2 and carry the same effective VARS1 "
        "rate 1/(U^3 T) as D20. Restrict editing to free tRNA. Assume "
        "2/T joint access for both RNA and amino acid."
    )
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    sites = share(substrate, capacity=ceiling * substrate, grant=proportional)
    supply = share(amino, capacity=ceiling * amino, grant=proportional)


charged = cell.stock(cytosol, "charged_trna_val_u20", U)
plain = cell.stock(cytosol, "eef1a1_gtp_val_u20", U)
marked = cell.stock(cytosol, "eef1a1_gtp_val_d20", U)
parts: tuple[Component, ...] = (
    ValineAccess(substrate=val.substrate, amino=val.valine),
    val.ValineCharging(ligase=val.vars1, free=val.valine, empty=val.substrate, charged=charged,
                       atp=val.atp_c, released=val.amp, phosphate=val.ppi).named("charge_val_u20"),
    TernaryRecruitment(charged=charged, factor=loaded, bound=plain).named("present_val_u20"),
    TernaryRecruitment(charged=val.charged, factor=loaded, bound=marked).named("present_val_d20"),
)
start: dict[Stock, Quantity] = {charged: 0 * U, plain: 0 * U, marked: 0 * U}

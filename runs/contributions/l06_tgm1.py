"""At matched calcium and soluble loricrin vary processed TGM1.
Follow TGM3 access and SPRR2D attachment. Count two loricrin chains
per dimer, one ammonium per new linkage and one calcium per active
TGM1 unit. Stop after the first interchain link.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l06_tgm3 import client
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_upb1 import ammonium
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LoricrinDimerization(Component):
    source = (
        "P22735 RHEA:54816, PMID 7592852 human loricrin in vitro. "
        "Select interchain linkage by TGM1 in a membrane-accessible "
        "subset. Assume one exchangeable Ca as for processed TGM3 "
        "with 1 T unit-input binding and residence. Use half the "
        "SPRR2D coefficient for two identical chains so unit input "
        "consumes one chain/T. Buffer protons."
    )
    available: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    bind = cycle(rate=binding * available * calcium,
                 per_cycle=[move(1, available, enzyme), spend(1, calcium)])
    release = cycle(rate=off * enzyme,
                    per_cycle=[move(1, enzyme, available), form(1, calcium)])
    link = cycle(rate=transfer * enzyme * chain * chain,
                 per_cycle=[spend(2, chain), form(1, dimer), form(1, nitrogen)], publish_extent=True)


available, active, linked = (cell.stock(cytosol, name, U) for name in (
    "processed_membrane_tgm1", "calcium_bound_tgm1", "interchain_loricrin_dimer",
))
parts: tuple[Component, ...] = (
    LoricrinDimerization(available=available, calcium=calcium, enzyme=active,
                         chain=client, dimer=linked, nitrogen=ammonium),
    Access(pool=client).named("soluble_loricrin_access"),
    Access(pool=available).named("tgm1_access"),
    synthesis(available, 0 * U / T, source="Optional mature membrane TGM1."),
    degradation(available, 0.1 / T, source="Borrow 10 T free TGM3 lifetime and bound protection."),
)
start: dict[Stock, Quantity] = {available: 0 * U, active: 0 * U, linked: 0 * U}

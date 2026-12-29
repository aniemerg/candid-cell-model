"""Human-GEM 2.2.0 MAR08413 (CC BY 4.0). P00441.
Compare cytosolic peroxide supply to PRDX1 for matched short
nuclear and cytosolic superoxide pulses while varying SOD1 entry.
Count Cu sites in both redox states and compartments. Two radicals
per completed cycle give one O2 and one peroxide. Buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_sod1 as ref
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class SOD1Exchange(Component):
    source = (
        "doi:10.1038/ncomms4446 supports human fibroblast SOD1 nuclear "
        "localization. Use effective basal exchange of resting sites "
        "without modeling signaling. Assume one nuclear per ten "
        "cytosolic resting sites at exchange balance, 5 T nuclear "
        "residence. Return before shared hepatocyte-proxy turnover."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(0.02 / T, nonnegative=True)
    exit_rate = parameter(0.2 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)
    leave = flow(source=inside, target=outside, rate=exit_rate * inside, publish_total=True)


class NuclearCopper(ref.CopperDismutation):
    source = (
        "MAR08413. Borrow cytosolic Cu/Zn SOD1 unit-input 1/T half "
        "reactions. Assume rapid nuclear pore exchange for peroxide "
        "and oxygen, local superoxide and no transcriptional effects."
    )


rest = cell.stock(nucleus, "sod1_cu2_sites", U)
reduced = cell.stock(nucleus, "sod1_cu1_sites", U)
radical = cell.stock(nucleus, "superoxide", U)
parts: tuple[Component, ...] = (
    SOD1Exchange(outside=ref.rest, inside=rest),
    NuclearCopper(oxidized_site=rest, reduced_site=reduced, radical=radical,
                  gas=ref.oxygen, product=ref.cytosolic),
    Access(pool=rest).named("nuclear_sod1_rest_access"),
    Access(pool=radical).named("nuclear_superoxide_access"),
)
start: dict[Stock, Quantity] = {rest: 0 * U, reduced: 0 * U, radical: 0 * U}

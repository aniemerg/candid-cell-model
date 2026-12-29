"""At matched mitotic cyclin B1-CDK1 and guanylated RNA compare
RNMT phosphorylation and cap output across WEE1 and DHX29 inputs.
Track inhibited complexes with active pairs in both compartments.
A complete inhibitory cycle converts one ATP to ADP and phosphate.
Exclude Thr14 and keep the oocyte WEE2 pool separate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l02_wee2 import NuclearWeeTwo
from runs.contributions.l04_rnmt_t77 import pair
from runs.contributions.l05_dhx29 import product
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MitoticWeeOne(NuclearWeeTwo):
    source = (
        "P30291 RHEA:10596, PMID 7743995, R-HSA-170070. Nuclear WEE1 "
        "Tyr15 transfer. Assume WEE2 unit-rate scale and rapid ATP "
        "exchange. Retain inhibited complexes in nucleus over this pulse."
    )


class Cdc25Return(Component):
    source = (
        "PMID 18604163 supports CDC25C action on CDK1, PMC1084057 "
        "human prophase nuclear entry. Assume access to nuclear pY15 "
        "complexes under permissive PLK1 and activation conditions. "
        "Lump maturation and import over the same 1 T as cyclin transit. "
        "Match WEE1 at unit inputs, buffer water and protons."
    )
    new: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    arrival = parameter(1 / T, nonnegative=True)
    hydrolysis = parameter(1 / (U * T), nonnegative=True)
    enter = flow(source=new, target=enzyme, rate=arrival * new)
    reset = cycle(rate=hydrolysis * enzyme * inhibited,
                  per_cycle=[move(1, inhibited, competent), form(1, pi)], publish_extent=True)


active = cell.stock(nucleus, "active_wee1", U)
inhibited = cell.stock(nucleus, "mitotic_ccnb1_cdk1_py15", U)
cdc25c = cell.stock(nucleus, "active_cdc25c", U)
parts: tuple[Component, ...] = (
    MitoticWeeOne(enzyme=active, competent=pair, inhibited=inhibited, donor=atp_c, spent=adp_c),
    Cdc25Return(new=product, enzyme=cdc25c, inhibited=inhibited, competent=pair, pi=phosphate_c),
    Access(pool=product).named("new_cdc25c_access"),
    Access(pool=pair).named("nuclear_mitotic_cdk1_access"),
    synthesis(active, 0 * U / T, source="Optional WEE1 arrival."),
    degradation(active, 0.1 / T, source="Assume WEE2 lifetime."),
    degradation(cdc25c, 0.1 / T, source="Retain new CDC25C lifetime after import."),
)
start: dict[Stock, Quantity] = {active: 0 * U, inhibited: 0 * U, cdc25c: 0 * U}

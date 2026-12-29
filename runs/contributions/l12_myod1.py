"""P15172, R-HSA-9943571. Mouse myoblast studies PMC1592768
support cooperation of HEB beta with MyoD at MYOG. Apply this
TCF12 isoform to the existing shared competent dimer. Vary HEB
beta at matched MYOD1, HIRA and accessible sites and compare MYOG
message export with MIR206 production. Replace the preformed pulse
with chains. Each dimer and its MYOG and MIR206 complexes count
one of each, including the CHD2-bound promoter intermediate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_mir206 import myod
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class MyodPairing(BAF45Binding):
    source = (
        "Borrow l07_e47 soluble bHLH pairing 1/(U T) and 0.5/T "
        "release. Assume only free dimers dissociate and protection "
        "from turnover during occupancy. Exclude alternative isoforms."
    )


chain = cell.stock(nucleus, "free_myod1", U)
heb = cell.stock(nucleus, "free_tcf12_beta", U)
parts: tuple[Component, ...] = (
    MyodPairing(scaffold=chain, partner=heb, assembled=myod),
    RemodelerAccess(pool=chain).named("myod1_monomer_access"),
    RemodelerAccess(pool=heb).named("tcf12_beta_access"),
    synthesis(chain, 0 * U / T, source="Optional nuclear myoblast MYOD1 delivery."),
    synthesis(heb, 0 * U / T, source="Optional nuclear HEB beta supply."),
    degradation(chain, 0.1 / T, source="Assume 10 T lifetime for unpaired MyoD."),
    degradation(heb, 0.1 / T, source="Match unpaired MyoD to isolate partner availability."),
)
start: dict[Stock, Quantity] = {chain: 0 * U, heb: 0 * U}

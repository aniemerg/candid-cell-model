"""Compare terminal disialic acid and branched disialyl-T on core 1.

At equal ST3GAL1 supply follow ST6GALNAC2/4 output and CMP return.
Each product holds two Neu5Ac on one site with distinct linkages.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_dystroglycan import golgi_stock, cmp
from runs.contributions.l06_st6galnac2 import donor, mono
from runs.contributions.l12_lactose import GalTransfer
from runs.protein_turnover import degradation, synthesis


class OLinkedDisialylation(GalTransfer):
    source = (
        "P61647 PMC1316308 recombinant human ST8SIA6 favors O-glycoprotein "
        "over ganglioside acceptors. Restrict to alpha2,3-sialylated core 1, "
        "leaving GM3 to ST8SIA1. Transfer one Neu5Ac from CMP-Neu5Ac "
        "to terminal Neu5Ac in alpha2,8 linkage, releasing CMP. Borrow "
        "ST6GALNAC4 shared site allocation and unit-input rate 1/T. H+ buffered."
    )


active = golgi_stock("active_st8sia6")
product = golgi_stock("core1_alpha28_alpha23_disialic_acid")
parts: tuple[Component, ...] = (
    OLinkedDisialylation(active=active, donor=donor, acceptor=mono, product=product, released=cmp),
    synthesis(active, 0 * U / T, source="Optional ST8SIA6-positive Golgi cohort."),
    degradation(active, 0.05 / T, source="Borrow ST6GALNAC2 mean lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, product: 0 * U}

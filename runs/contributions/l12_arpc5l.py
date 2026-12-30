"""PMID 26655834, mixed cellular and in vitro evidence for enhanced
nucleation and roughly twofold slower network disassembly with B/5L
versus A/5. Test a cortactin-permissive, coronin-exposed pulse.
Compare daughter ACTB incorporation at equal accessory set supply.
Count one common five and one isoform set per new heptamer across
latent, mobile and engaged forms. Include l02_arp_sets mixed pairs
in the common balance. No second supply of the core.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_arp_sets import ArpPartition, VariantGrowth, arp, prime, common, energy, filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class IsoformPartition(ArpPartition):
    source = (
        "Use accounting sets A/5 and B/5L with the shared 1/(U T) "
        "assembly assumption. No stable free heterodimer implied."
    )


class BranchRetention(arp.SideBinding):
    source = (
        "Transfer the network disassembly ratio to branch residence "
        "as a proxy. Use 0.3/T for A/5 and 0.15/T for B/5L. Approximate "
        "greater nucleation by 1.5-fold higher productive recruitment "
        "at equal available filament, leaving daughter elongation equal."
    )


def cohort(label):
    return tuple(cell.stock(cytosol, label + "_" + state, U)
                 for state in ("sets", "unprimed", "free", "engaged"))


a = cohort("arpc1a_5")
b = cohort("arpc1b_5l")
parts: tuple[Component, ...] = (
    Access(pool=common).named("arp_common_five_access"),
    IsoformPartition(common=common, pair_a=a[0], pair_b=b[0], a=a[1], b=b[1]),
    *(part for label, (_, latent, free, held), on, off in (
        ("arp_a5", a, 0.7, 0.3), ("arp_b5l", b, 1.05, 0.15),
    ) for part in (
        prime.ArpPriming(latent=latent, competent=free, atp=energy.atp_c, adp=energy.adp_c).named(label + "_prime"),
        BranchRetention(polymer=filament, available=free, recruited=held,
                        association=on / (U * T), dissociation=off / T).named(label + "_bind"),
        VariantGrowth(recruited=held, monomer=actb_protein, polymer=filament).named(label + "_grow"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in a + b}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=a[0]).named("bl_l12_arpc5l_a_0_access"),
)
# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=b[0]).named("bl_l12_arpc5l_b_0_access"),
)

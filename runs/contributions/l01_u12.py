"""Assemble additional recognition capacity for the existing minor pathway.

For a fixed-input comparison start with recognition depleted and supply
0.1 U free U11 and either 0.1 U or 0.05 U free U12. The existing pre-B
reaction commits one di-snRNP, returning it upon activation. Each free
particle plus recognition plus pre_b counts its own input cohort. No
change to major U5 or the separate minor tri-snRNP pool.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_minor_preb import recognition
from runs.nuclear_inventory import cell, nucleus


class MinorParticlePairing(Component):
    source = (
        "R03 CPX-26487 Complex properties: U12 associates with U11 "
        "before substrate recognition. PMID 15146077, HeLa nuclear "
        "extract gradient fractions distinguish 12S U11 and 18S U11/U12. "
        "PMID 38484052 resolves both snRNPs in human minor pre-B at "
        "3.3 angstroms. Count one each, already assembled with their "
        "proteins. Assume pairing persists over the comparison."
    )
    u11: Stock = reads_amount(U)
    u12: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    # At 0.1 U of each, halve both free pools in 1 T, the synthetic
    # residence time of the shared pre-B step. Sedimentation gives no rate.
    association = parameter(10 / (U * T), nonnegative=True)
    pair = cycle(
        rate=association * u11 * u12,
        per_cycle=[spend(1, u11), spend(1, u12), form(1, paired)],
        publish_extent=True,
    )


u11 = cell.stock(nucleus, "minor_u11_particle", U)
u12 = cell.stock(nucleus, "minor_u12_particle", U)
assembly = MinorParticlePairing(u11=u11, u12=u12, paired=recognition)
parts: tuple[Component, ...] = (assembly,)
# The default tracked cohort is already paired in l04_minor_preb.
start: dict[Stock, Quantity] = {u11: 0 * U, u12: 0 * U}

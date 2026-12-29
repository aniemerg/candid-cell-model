"""Allocate an optional finite pulse of shared prefoldin subunits.

HEK293 PFDN2 DIP-MS (doi:10.1038/s41592-024-02211-y, PMC11009110)
resolves canonical PFD from PFD-like (PFDL) assemblies. See also Fig. 4,
doi:10.1186/s13578-020-00446-8, for PFDN2 and PFDN6 membership in both.
Pool one equivalent of each as an available set, without assuming a dimer.
Test subunit competition upstream of CCT. Direct PAQosome-to-CCT client
transfer and hybrid intermediates are left unresolved.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.l02_folding import pfd
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PrefoldinAssembly(Component):
    source = (
        "R03 CPX-6149 identifiers (one of each subunit), CPX-6145 "
        "Description and identifiers (inferred, (0) multiplicities unknown). "
        "Represent the remaining components as complementary capacity units. "
        "Lump PFDL incorporation into PAQosome assembly. Treat both products "
        "as stable over 4 T. No synthesis, disassembly or degradation of this pulse."
    )
    shared: Stock = reads_amount(U)
    canonical: Stock = reads_amount(U)
    alternative: Stock = reads_amount(U)
    prefoldin: Stock = reads_amount(U)
    paqosome: Stock = reads_amount(U)

    # Assume equal routes at matched supply, ~1 T assembly scale at 1 U.
    # Interaction proteomics gives no association rates or absolute pool sizes.
    ceiling = parameter(2 / T, nonnegative=True)
    allocation = share(shared, capacity=ceiling * shared, grant=proportional)
    canonical_rate = parameter(1 / (U * T), nonnegative=True)
    alternative_rate = parameter(1 / (U * T), nonnegative=True)
    build = cycle(
        rate=canonical_rate * shared * canonical,
        per_cycle=[spend(1, shared), spend(1, canonical), form(1, prefoldin)],
        publish_extent=True,
    )
    divert = cycle(
        rate=alternative_rate * shared * alternative,
        per_cycle=[spend(1, shared), spend(1, alternative), form(1, paqosome)],
    )


shared = cell.stock(cytosol, "pfdn2_pfdn6_sets", U)
canonical = cell.stock(cytosol, "canonical_pfd_complements", U)
alternative = cell.stock(cytosol, "paqosome_complements", U)
paqosome = cell.stock(cytosol, "new_paqosome", U)
assembly = PrefoldinAssembly(
    shared=shared, canonical=canonical, alternative=alternative, prefoldin=pfd, paqosome=paqosome,
)
parts: tuple[Component, ...] = (assembly,)
# No additional pulse by default. Endogenous reserve amounts remain unknown.
start: dict[Stock, Quantity] = {shared: 0 * U, canonical: 0 * U, alternative: 0 * U, paqosome: 0 * U}

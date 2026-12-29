"""NHERF1 is a regulator, not the pore (O14745 rows 23977, 24108, ISS).

UniProt P31641 SLC6A6 reaction: 1 GABA, 2 Na+, 1 Cl- move inward together.
Assume favorable gradients over a pulse, no reverse transport, competing
taurine, voltage feedback or GABA metabolism. Shared Na/K pump and SNAT1
see the redistributed sodium. Follow both ion sides as in l10_nak.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TauT(Component):
    source = (
        "doi:10.1248/bpb.b17-00664. In Xenopus oocytes coexpression gave "
        "1.5-fold uptake, with a trend toward increased Vmax. Apply this "
        "fold at 1 U NHERF1, keeping GABA affinity fixed. Rapid scaffold "
        "equilibration with half response at an assumed 1 U. Human effect unknown."
    )
    transporter: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    # At 3 U Na and 1 U chloride match the unenhanced limiting flux
    # of l05_snat1 at 1 U transporter (0.3 U/T). Linear ion availability
    # proxies, without inferring kinetic orders from transport stoichiometry.
    turnover = parameter(0.1 / (U * U * T), nonnegative=True)
    gain = parameter(1 * U / U, nonnegative=True)
    uptake = cycle(
        rate=turnover * transporter * na_o * cl_o * outside / (outside + 1 * U)
        * (1 + gain * scaffold / (scaffold + 1 * U)),
        per_cycle=[spend(1, outside), spend(2, na_o), spend(1, cl_o),
                   form(1, inside), form(2, na_i), form(1, cl_i)],
        publish_extent=True,
    )


taut = cell.stock(cytosol, "surface_slc6a6", U)
nherf1 = cell.stock(cytosol, "available_nherf1", U)
outside = cell.stock(cytosol, "gaba_outside", U)
inside = cell.stock(cytosol, "gaba", U)
chloride_out = cell.stock(cytosol, "chloride_outside", U)
chloride_in = cell.stock(cytosol, "chloride", U)
transport = TauT(
    transporter=taut, scaffold=nherf1, outside=outside, inside=inside,
    na_o=sodium_out, na_i=sodium_in, cl_o=chloride_out, cl_i=chloride_in,
)
parts: tuple[Component, ...] = (transport, *(
    process for protein in (taut, nherf1) for process in (
        synthesis(protein, 0.1 * U / T, source="Assumed delivery balancing removal at 1 U."),
        degradation(protein, 0.1 / T, source="Borrow 10 T mean lifetime from SNAT1 scenario."),
    )
))
# Add a GABA pulse explicitly. Track one initially external chloride cohort.
start: dict[Stock, Quantity] = {
    taut: 1 * U, nherf1: 1 * U, outside: 0 * U, inside: 0 * U,
    chloride_out: 1 * U, chloride_in: 0 * U,
}

"""NHERF1 is a regulator, not the pore (O14745 rows 23977, 24108, ISS).

UniProt P31641 SLC6A6 reaction: 1 GABA, 2 Na+, 1 Cl- move inward together.
Assume favorable gradients over a pulse, no reverse transport or voltage
feedback. Include competing taurine with the same ion stoichiometry. Shared Na/K pump and SNAT1
see the redistributed sodium. Follow both ion sides as in l10_nak.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_csad import product as taurine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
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
    tau_o: Stock = reads_amount(U)
    tau_i: Stock = reads_amount(U)
    na_o: Stock = reads_amount(U)
    na_i: Stock = reads_amount(U)
    cl_o: Stock = reads_amount(U)
    cl_i: Stock = reads_amount(U)
    # At 3 U Na and 3 U chloride match the unenhanced limiting flux
    # of l05_snat1 at 1 U transporter (0.3 U/T). Linear ion availability
    # proxies, without inferring kinetic orders from transport stoichiometry.
    turnover = parameter((0.1 / 3) / (U * U * T), nonnegative=True)
    gain = parameter(1 * U / U, nonnegative=True)
    # P31641 reports taurine Km 3.8 µM. Assume a local 38 µM/U map
    # and equal maximal turnovers. Preserve the GABA-only 1 U scale.
    half_tau = parameter(0.1 * U, within=(0.001, 1000))
    _tau = tau_o / half_tau
    _gaba = outside / (1 * U)
    _capacity = (turnover * transporter * na_o * cl_o
                 * (1 + gain * scaffold / (scaffold + 1 * U)) / (1 + _gaba + _tau))
    recover_taurine = cycle(
        rate=_capacity * _tau,
        per_cycle=[spend(1, tau_o), spend(2, na_o), spend(1, cl_o),
                   form(1, tau_i), form(2, na_i), form(1, cl_i)],
        publish_extent=True,
    )
    uptake = cycle(
        rate=_capacity * _gaba,
        per_cycle=[spend(1, outside), spend(2, na_o), spend(1, cl_o),
                   form(1, inside), form(2, na_i), form(1, cl_i)],
        publish_extent=True,
    )


taut = cell.stock(cytosol, "surface_slc6a6", U)
nherf1 = cell.stock(cytosol, "available_nherf1", U)
outside = cell.stock(cytosol, "gaba_outside", U)
inside = cell.stock(cytosol, "gaba", U)
tau_o = cell.stock(cytosol, "outside_taurine", U)
transport = TauT(
    tau_o=tau_o, tau_i=taurine,
    transporter=taut, scaffold=nherf1, outside=outside, inside=inside,
    na_o=sodium_out, na_i=sodium_in, cl_o=chloride_out, cl_i=chloride_in,
)
parts: tuple[Component, ...] = (transport, *(
    process for protein in (taut, nherf1) for process in (
        synthesis(protein, 0.1 * U / T, source="Assumed delivery balancing removal at 1 U."),
        degradation(protein, 0.1 / T, source="Borrow 10 T mean lifetime from SNAT1 scenario."),
    )
))
# Add a GABA pulse explicitly. Use the shared SLC6A14 chloride pools.
start: dict[Stock, Quantity] = {
    tau_o: 0 * U, taut: 1 * U, nherf1: 1 * U, outside: 0 * U, inside: 0 * U,
}

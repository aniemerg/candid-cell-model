"""An optional surface chloride conductance and its K-Cl return pathway.

CPX-2167 Identifiers (ECO:0000353), human receptor cryo-EM PDB 6I53.
Assemble two alpha1, two beta3 and one gamma2. Pool ER quality control
into assembly and use existing COPII transport and surface delivery.
A closed pulse of folded subunits excludes synthesis and loss during
transit. Each pentamer holds one coat slot until uncoating.

Count free GABA, two ligands per open channel and cumulative uptake. Compare an
assembly-limited pulse with equal bath GABA and chloride inventories.
Assume negligible voltage difference, equal effective volumes and ideal
solutions. KCC2 restores chloride only if the imposed K gradient supports
outward KCl flux. The shared Na/K pump responds to K redistribution.
No prediction of excitability, voltage or physiological gating times.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l10_nak as ions, l11_copii as coat
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l08_taut import outside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class GabaAssembly(Component):
    source = (
        "CPX-2167. Assume sequential alpha-beta pairing then recruitment "
        "of two pairs and one gamma. Illustrative mass action, 1 U/T at "
        "unit inputs, with no partial complexes reaching the surface."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    gamma: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    completion = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(
        rate=association * alpha * beta,
        per_cycle=[spend(1, alpha), spend(1, beta), form(1, pair)],
    )
    close_ring = cycle(
        rate=completion * pair * pair * gamma,
        per_cycle=[spend(2, pair), spend(1, gamma), form(1, assembled)],
        publish_extent=True,
    )


class GabaChloride(Component):
    source = (
        "CPX-2167 Description. Collapse two beta-alpha binding events and "
        "opening into one reversible two-ligand step. Omit desensitization. "
        "Assume symmetric chloride passage and 1/T opening at unit ligand. "
        "Share bath ligand proportionally with surface uptake above 2/T."
    )
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    passage = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(ligand, capacity=ceiling * ligand, grant=proportional)
    activate = cycle(
        rate=binding * closed * ligand * ligand,
        per_cycle=[spend(1, closed), spend(2, ligand), form(1, opened)],
    )
    reset = cycle(
        rate=release * opened,
        per_cycle=[spend(1, opened), form(2, ligand), form(1, closed)],
    )
    enter = flow(source=outside, target=inside, rate=passage * opened * outside, publish_total=True)
    exit = flow(source=inside, target=outside, rate=passage * opened * inside, publish_total=True)


class KClTransport(Component):
    source = (
        "UniProt Q9H2X9 SLC12A5. Assume electroneutral 1:1 cotransport "
        "with reversible net direction and illustrative low occupancy "
        "coefficients slower than open channel passage at unit input."
    )
    active: Stock = reads_amount(U)
    ki: Stock = reads_amount(U)
    ko: Stock = reads_amount(U)
    ci: Stock = reads_amount(U)
    co: Stock = reads_amount(U)
    rate = parameter(0.2 / (U * U * T), nonnegative=True)
    outward = cycle(
        rate=rate * active * ki * ci,
        per_cycle=[move(1, ki, ko), move(1, ci, co)], publish_extent=True,
    )
    inward = cycle(
        rate=rate * active * ko * co,
        per_cycle=[move(1, ko, ki), move(1, co, ci)], publish_extent=True,
    )


alpha1 = cell.stock(cytosol, "er_gabra1", U)
beta3 = cell.stock(cytosol, "er_gabrb3", U)
gamma2 = cell.stock(cytosol, "er_gabrg2", U)
pair = cell.stock(cytosol, "er_gabra1_gabrb3", U)
assembled, loaded, outbound, golgi, closed, opened = (
    cell.stock(cytosol, "cpx2167_" + name, U)
    for name in ("er", "loaded", "outbound", "golgi", "closed", "open")
)
kcc2 = cell.stock(cytosol, "surface_kcc2", U)
assembly = GabaAssembly(alpha=alpha1, beta=beta3, gamma=gamma2, pair=pair, assembled=assembled)
export = coat.Budding(
    cargo=assembled, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("cpx2167_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=closed).named("cpx2167_delivery")
gate = GabaChloride(
    closed=closed, opened=opened, ligand=outside, inside=chloride_in, outside=chloride_out,
)
restore = KClTransport(
    active=kcc2, ki=ions.potassium_in, ko=ions.potassium_out, ci=chloride_in, co=chloride_out,
)
parts: tuple[Component, ...] = (
    assembly, export, delivery, gate, restore,
    synthesis(kcc2, 0 * U / T, source="No added transporter synthesis during the closed pulse."),
    degradation(kcc2, 0.05 / T, source="Assume a 20 T mean surface lifetime."),
)
# Supply optional cohorts explicitly, including KCC2 if present in the state.
start: dict[Stock, Quantity] = {
    stock: 0 * U for stock in (
        alpha1, beta3, gamma2, pair, assembled, loaded, outbound, golgi, closed, opened, kcc2,
    )
}

"""At fixed GMPR1 and cGMP input, vary GMPR2 and follow GUK1 access.
One GMP yields one IMP and ammonium, oxidizing one NADPH. Compare
with IMP occupancy disabled to isolate feedback from extra capacity.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gmpr import gmp, imp, ammonium, nadph, nadp, gtp, xmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs import expression_sources
from runs.protein_turnover import degradation


class GmprTwo(Component):
    source = (
        "Q9P2T1 RHEA:17185 reductive direction, buffered protons. "
        "Purified human GMPR2 apparent Km 17.4 uM GMP and 26.6 uM NADPH "
        "(PMID 12009299). Assume separable saturation at 20 uM/U and "
        "1/T per site as in l01_gmpr. Human IMP-NADPH complex (PMID "
        "22037469) motivates optional competitive occupancy. Weight 1 "
        "assumes IMP Ki equal to GMP Km, zero omits unmeasured inhibition. "
        "GTP activation and XMP inhibition follow l01_gmpr (PMID 218932, "
        "erythrocyte enzyme, isoforms unresolved), with the same assumed "
        "settings and the earlier rate kept at the default 1 U GTP."
    )
    sites: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    nitrogen: Stock = reads_amount(U)
    activator: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.87 * U, within=(0.001, 1000))
    donor_km = parameter(1.33 * U, within=(0.001, 1000))
    weight = parameter(0, nonnegative=True)
    gain = parameter(1, nonnegative=True)
    gtp_half = parameter(1 * U, within=(0.001, 1000))
    ki = parameter(0.087 * U, within=(0.001, 1000))
    deaminate = cycle(
        rate=2 * maximum * sites * substrate / (km * (1 + inhibitor / ki) + substrate + weight * product)
             * donor / (donor_km + donor) * (1 + gain * activator / (gtp_half + activator)) / 3,
        per_cycle=[move(1, substrate, product), move(1, donor, oxidized), form(1, nitrogen)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_gmpr2", U)
route = GmprTwo(sites=active, substrate=gmp, product=imp, donor=nadph, oxidized=nadp,
                nitrogen=ammonium, activator=gtp, inhibitor=xmp)
# GMPR2 forms a 4-chain enzyme. Mature GMPR2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
gmpr2_assembly = homomer(
    "GMPR2", cytosol, active, ((1, 1, 2), (2, 2, 4)),
    particles=False, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB Q9P2T1 (GMPR2), RHEA:17185. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
# Final delivery supplies free GMPR2 chains for the assembly route.
expression_birth = expression_sources.supply(
    "GMPR2", gmpr2_assembly.chain, 0 * U / T,
    source='Optional GMPR2 cohort, no expression ratio inferred.',
    route="rapid", existing_message=True,
)
parts: tuple[Component, ...] = (
    route,
    *expression_birth.parts,
    degradation(active, 0.05 / T, source="Borrow illustrative GMPR1 mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start.update(expression_birth.start)
parts = (*parts, *gmpr2_assembly.parts)
start.update(gmpr2_assembly.start)

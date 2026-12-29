"""Limit the first CoA precursor step at the mitochondrial outer boundary.

PMID 23152917 localizes human mitochondrial PANK2 to the intermembrane
space. In the present two-pool description, book its dedicated enzyme
against cytosol and assume rapid outer membrane metabolite exchange.
No access to the matrix acetyl-CoA pool. This proxy can be replaced when
intermembrane transport is explicit.

For equal pantothenate pulses vary the NAA80 donor stock. Follow the
shared ATP pump and phosphorylated precursor. Conserve total pantothenate
moieties and transfer one ATP to ADP per event. Stop before PPCS.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import donor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PantothenateKinase(Component):
    source = (
        "CPX-26669 Identifiers and Description, Q9BZ23-1 homodimer, "
        "RHEA:16373. PMID 17242360 purified human PanK2 shows acetyl-CoA "
        "competition with ATP. Assume independent pantothenate saturation "
        "and buffered acylcarnitine. Effective turnover per active dimer "
        "absorbs site coupling. Synthetic half scales 0.5 U pantothenate "
        "and 1 U ATP, doubling apparent ATP half scale at 1 U donor."
    )
    dimer: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    competition = parameter(1, nonnegative=True)
    phosphorylate = cycle(
        rate=turnover * dimer * substrate / (substrate + 0.5 * U)
        * atp / (atp + 1 * U + competition * inhibitor),
        per_cycle=[move(1, substrate, precursor), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "ims_active_pank2_dimers", U)
pantothenate = cell.stock(cytosol, "pantothenate", U)
precursor = cell.stock(cytosol, "phosphopantothenate", U)
kinase = PantothenateKinase(
    dimer=active, substrate=pantothenate, precursor=precursor, inhibitor=donor, atp=atp_c, adp=adp_c,
)
parts: tuple[Component, ...] = (
    kinase,
    synthesis(active, 0.025 * U / T, source="Effective import, processing and dimer assembly."),
    degradation(active, 0.1 / T, source="Assume long lifetime relative to precursor turnover."),
)
# Balanced illustrative dimer supply. Add a substrate pulse explicitly.
start: dict[Stock, Quantity] = {active: 0.25 * U, pantothenate: 0 * U, precursor: 0 * U}

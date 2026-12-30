"""Follow a matrix arginine pulse into a representative elongation step.

Edvardson et al. (PMID 17847012, https://pmc.ncbi.nlm.nih.gov/articles/PMC2227936/)
measured a mitochondrial tRNA-Arg:tRNA-Leu ratio at 6% of control in
human patient fibroblasts. Keep carrier abundance distinct from charging
activity. A short comparison holds the total carrier pool fixed,
omitting long-term RNA loss.
All U amounts and T rates below are illustrative.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter,
    reads_amount, spend,
)
from runs import expression_sources
from runs.contributions import l03_mrps10 as m
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ArgCharging(Component):
    source = (
        "R03 Q5T160 row 471190 (matrix, TAS), 471178 (GO:0004814, IMP). "
        "Pool activation and transfer per UniProt Q5T160 catalytic activity. "
        "Assume unsaturated substrate response. With 2 U Arg, 3 U ATP and "
        "1 U enzyme the initial rate per carrier is 0.6/T, comparable to "
        "matrix translation on the model timescale."
    )
    active: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    uncharged: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    activity = parameter(0.1 / (U * U * U * T), nonnegative=True)
    charge = cycle(
        rate=activity * active * arg * uncharged * atp,
        per_cycle=[spend(1, arg), spend(1, uncharged), spend(1, atp),
                   form(1, charged), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


class ArgElongation(Component):
    source = (
        "R03 Q5T160 GO:0032543. Assume each generic matrix peptide in the "
        "pulse accepts one further arginine. Use competent small subunits "
        "as a proxy for translating ribosomes, with partner supply and "
        "GTP buffered. Borrow a 1/T rate at unit pools from MatrixTranslation."
    )
    ribosomes: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    uncharged: Stock = reads_amount(U)
    acceptor: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=turnover * ribosomes * charged * acceptor,
        per_cycle=[spend(1, charged), spend(1, acceptor),
                   form(1, uncharged), form(1, extended)],
    )


active = cell.stock(matrix, "active_rars2", U)
arginine = cell.stock(matrix, "arginine", U)
free = cell.stock(matrix, "trna_arg", U)
loaded = cell.stock(matrix, "arginyl_trna", U)
amp = cell.stock(matrix, "amp", U)
ppi = cell.stock(matrix, "diphosphate", U)
extended = cell.stock(matrix, "arginine_extended_peptide", U)

# Assume slow effective replacement relative to charging, balanced at 1 U.
supply = synthesis(active, 0.05 * U / T, source="Pooled RARS2 delivery and maturation.")
loss = degradation(active, 0.05 / T, source="Illustrative active lifetime of 20 T.")
charging = ArgCharging(active=active, arg=arginine, uncharged=free, charged=loaded,
                       atp=atp_m, amp=amp, ppi=ppi)
elongation = ArgElongation(ribosomes=m.small, charged=loaded, uncharged=free,
                           acceptor=m.peptide, extended=extended)
parts: tuple[Component, ...] = (supply, loss, charging, elongation)
# Track only the added Arg pulse and its products. Default pulse is absent.
start: dict[Stock, Quantity] = {
    active: 1 * U, arginine: 0 * U, free: 1 * U, loaded: 0 * U,
    amp: 0 * U, ppi: 0 * U, extended: 0 * U,
}


# RARS2 (UniProt Q5T160, RHEA:20301) supplies the matrix pool read by ArgCharging.
# Combine matrix entry and maturation into one effective transit. Count each completed chain
# once after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
from runs.protein_lifetimes import lifetime as measured_lifetime

life_rars2 = measured_lifetime("RARS2", active)
parts = life_rars2.renew(parts)
start.update(life_rars2.start)
expression_birth = expression_sources.replace_supply(
    parts, "RARS2", life_rars2.arrival, route="matrix", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=ppi).named("bl_l03_rars2_ppi_access"),
)
